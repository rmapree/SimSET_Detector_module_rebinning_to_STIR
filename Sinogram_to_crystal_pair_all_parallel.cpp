#include "stir/ProjData.h"
#include "stir/ProjDataInterfile.h"
#include "stir/ProjDataInMemory.h"
#include "stir/IO/read_from_file.h"
#include "stir/Array.h"
#include "stir/shared_ptr.h"

#include "stir/ProjDataInfoCylindricalNoArcCorr.h"
#include "stir/ProjDataInfoBlocksOnCylindricalNoArcCorr.h"
#include "stir/ProjDataInfoGeneric.h"
#include "stir/DetectionPositionPair.h"
#include "stir/ProjDataFromStream.h"

#include <omp.h>
#include <iostream>
#include <stdexcept>
#include <cstdlib>
#include <vector>
#include <memory>
#include <typeinfo>

#ifdef __GNUG__
  #include <cxxabi.h>
#endif

using namespace stir;



std::vector<float> load_grid_to_memory(const std::string& path, int rows, int cols)
{
    std::ifstream in(path, std::ios::binary);
    if (!in)
        throw std::runtime_error("Cannot open grid file '" + path + "' for loading");

    const std::uint64_t total = static_cast<std::uint64_t>(rows) * static_cast<std::uint64_t>(cols);

    std::vector<float> grid;
    grid.resize(static_cast<std::size_t>(total));

    in.read(reinterpret_cast<char*>(grid.data()),
            static_cast<std::streamsize>(grid.size() * sizeof(float)));
    if (!in)
        throw std::runtime_error("Failed to read full grid into memory");

    return grid;
}

inline float grid_get(const std::vector<float>& grid, int row, int col, int cols)
{
    const std::size_t idx =
        static_cast<std::size_t>(row) * static_cast<std::size_t>(cols)
        + static_cast<std::size_t>(col);
    return grid[idx];
}

static std::string demangle(const char* name)
{
#ifdef __GNUG__
    int status = 0;
    char* dem = abi::__cxa_demangle(name, 0, 0, &status);
    std::string out = (status == 0 && dem) ? dem : name;
    std::free(dem);
    return out;
#else
    return name;
#endif
}

// row    = global axial crystal index    (0..num_rings-1)
// col    = global tangential crystal idx (0..num_dets_per_ring-1)
// block_rows, block_cols = crystals per block
// num_block_cols         = number of blocks tangentially per ring
// pretty sure this is wrong because of STIR rings not lining up with whole blocks
int to_running_index_ring_major(const DetectionPosition<>& p,
                                int dets_per_ring)
{
    const int ring = p.axial_coord();        // 0..11
    const int det  = p.tangential_coord();   // 0..125
    return ring * dets_per_ring + det;       // 0..1511 (0-based)
}


int crystal_running_index(int ring,
                          int det,
                          int block_rows,      // 2
                          int block_cols,      // 9
                          int num_block_cols)  // 14
{
    const int block_row = ring / block_rows;      // 0..11
    const int block_col = det / block_cols;      // 0..13

    const int block_index = block_row * num_block_cols + block_col; // 0..13

    const int inner_row = ring % block_rows;      // 0..1
    const int inner_col = det % block_cols;       // 0..8

    const int index_in_block = inner_row * block_cols + inner_col; // 0..17

    // 1-based index, range 1..1512
    return block_index * (block_rows * block_cols) + index_in_block;
}


int to_running_index(const DetectionPosition<>& p,
                     int num_rings_stir,
                     int dets_per_ring,
                     int block_rows,
                     int block_cols,
                     int num_block_cols)
{
    int ring = p.axial_coord();      // 0..11
    int det  = p.tangential_coord(); // 0..125

        // 1) flip tangential direction if STIR and SimSET run opposite ways
    //det = (dets_per_ring - 1) - det;

    // 2) flip axial direction if STIR axial increases opposite to SimSET
    //ring = (num_rings_stir - 1) - ring;

    return crystal_running_index(ring, det,
                                 block_rows, block_cols,
                                 num_block_cols);
}


void print_basic_info(const shared_ptr<ProjData>& pd,
                      const shared_ptr<const ProjDataInfoBlocksOnCylindricalNoArcCorr>& info_noarc)
{
    auto pinfo   = pd->get_proj_data_info_sptr();
    auto scanner = pinfo->get_scanner_ptr();

    if (!scanner)
        throw std::runtime_error("ProjData has no Scanner info.");

    std::cout << "Scanner type: " << scanner->get_name() << "\n";
    std::cout << "Dynamic ProjDataInfo type: "
              << demangle(typeid(*pinfo).name()) << "\n";

    std::cout << "min_tangential_pos_num = "
              << info_noarc->get_min_tangential_pos_num() << "\n";
    std::cout << "max_tangential_pos_num = "
              << info_noarc->get_max_tangential_pos_num() << "\n";
    std::cout << "num_views              = "
              << info_noarc->get_num_views() << "\n";
}


static const std::streamoff HEADER_BYTES = 32768;
static const int            GRIDS        = 2;
int ROWS = 0;
int COLS = 0;

struct SimsetGridFile {
    std::ifstream in;

    explicit SimsetGridFile(const std::string& path)
        : in(path, std::ios::binary)
    {
        if (!in)
            throw std::runtime_error("Cannot open grid file '" + path + "'");
    }

    float get(int row, int col) {
        const std::uint64_t idx =
            (std::uint64_t)row * (std::uint64_t)COLS + (std::uint64_t)col;

        const std::uint64_t byte_off = idx * sizeof(float);

        in.seekg((std::streamoff)byte_off, std::ios::beg);

        float v = 0.f;
        in.read(reinterpret_cast<char*>(&v), sizeof(float));
        if (!in) throw std::runtime_error("Failed reading grid value");
        return v;
    }
};


void split_simset_grids_streaming(
    const std::string& in_path,
    const std::string& out_grid0_path,
    const std::string& out_grid1_path)
{
    std::ifstream in(in_path, std::ios::binary);
    if (!in)
        throw std::runtime_error("Cannot open SimSET file '" + in_path + "'");

    // Calculate sizes safely in 64-bit
    const std::uint64_t floats_per_grid =
        static_cast<std::uint64_t>(ROWS) * static_cast<std::uint64_t>(COLS);
    const std::uint64_t bytes_per_grid =
        floats_per_grid * sizeof(float);

    // Check file size
    in.seekg(0, std::ios::end);
    const std::uint64_t fsize = static_cast<std::uint64_t>(in.tellg());
    std::cerr << "ROWS=" << ROWS << ", COLS=" << COLS
          << ", bytes_per_grid=" << bytes_per_grid
          << ", expected_total=" << (HEADER_BYTES + GRIDS * bytes_per_grid)
          << ", file_size=" << fsize << "\n";

    if (fsize < HEADER_BYTES + GRIDS * bytes_per_grid)
        throw std::runtime_error("File too small for expected SimSET data");
    

    // Open output files
    std::ofstream out0(out_grid0_path, std::ios::binary);
    std::ofstream out1(out_grid1_path, std::ios::binary);
    if (!out0 || !out1)
        throw std::runtime_error("Cannot open output grid files");

    // Chunked buffer (64 MB is a good balance)
    constexpr std::size_t CHUNK_BYTES = 64ull * 1024ull * 1024ull;
    std::vector<char> buffer(CHUNK_BYTES);

    auto copy_grid = [&](std::uint64_t src_offset, std::ofstream& out)
    {
        in.clear();
        in.seekg(static_cast<std::streamoff>(src_offset), std::ios::beg);
        if (!in)
            throw std::runtime_error("seekg failed");

        std::uint64_t remaining = bytes_per_grid;
        while (remaining > 0)
        {
            const std::size_t to_read =
                (remaining < CHUNK_BYTES)
                    ? static_cast<std::size_t>(remaining)
                    : CHUNK_BYTES;

            in.read(buffer.data(), static_cast<std::streamsize>(to_read));
            if (!in)
                throw std::runtime_error("Unexpected EOF while reading SimSET grid");

            out.write(buffer.data(), static_cast<std::streamsize>(to_read));
            if (!out)
                throw std::runtime_error("Write failed");

            remaining -= to_read;
        }
    };

    // Layout: [header][grid0][grid1]
    const std::uint64_t grid0_offset = HEADER_BYTES;
    const std::uint64_t grid1_offset = HEADER_BYTES + bytes_per_grid;

    copy_grid(grid0_offset, out0);
    copy_grid(grid1_offset, out1);
}



template <class InfoType>
void overwrite_projdata_with_simset_impl(
    const shared_ptr<ProjData>& pd,
    const shared_ptr<const InfoType>& info_noarc,
    const std::vector<float>& grid,
    int num_rings,
    bool use_scatter,
    int block_rows,
    int block_cols,
    int num_block_cols)
{
    auto pd_mem = std::dynamic_pointer_cast<ProjDataInMemory>(pd);
    if (!pd_mem)
        throw std::runtime_error(
            "overwrite_projdata_with_simset: ProjData is not ProjDataInMemory; "
            "create an in-memory copy first.");

    const int min_seg   = info_noarc->get_min_segment_num();
    const int max_seg   = info_noarc->get_max_segment_num();
    const int num_views = info_noarc->get_num_views();
    const int min_tp    = info_noarc->get_min_tangential_pos_num();
    const int max_tp    = info_noarc->get_max_tangential_pos_num();

    auto pinfo   = pd->get_proj_data_info_sptr();
    auto scanner = pinfo->get_scanner_ptr();

    if (!scanner)
        throw std::runtime_error("ProjData has no Scanner info in overwrite_projdata_with_simset_impl");

    // Parallel over segment and view
#pragma omp parallel for collapse(2) schedule(dynamic)
    for (int seg = min_seg; seg <= max_seg; ++seg)
    {
        for (int view = 0; view < num_views; ++view)
        {
            const int min_ax = info_noarc->get_min_axial_pos_num(seg);
            const int max_ax = info_noarc->get_max_axial_pos_num(seg);

            for (int ax = min_ax; ax <= max_ax; ++ax)
            {
                for (int tp = min_tp; tp <= max_tp; ++tp)
                {
                    Bin bin;
                    bin.segment_num()        = seg;
                    bin.view_num()           = view;
                    bin.axial_pos_num()      = ax;
                    bin.tangential_pos_num() = tp;

                    std::vector<DetectionPositionPair<>> det_pos_pairs;
                    info_noarc->get_all_det_pos_pairs_for_bin(det_pos_pairs, bin);
                    if (det_pos_pairs.empty())
                        continue;

                    float new_val = 0.F;

                    for (const auto& pair : det_pos_pairs)
                    {
                        const auto& p1 = pair.pos1();
                        const auto& p2 = pair.pos2();

                        int idx1 = to_running_index(p1, num_rings,
                                  scanner->get_num_detectors_per_ring(),
                                  block_rows, block_cols, num_block_cols);
                        int idx2 = to_running_index(p2, num_rings,
                                  scanner->get_num_detectors_per_ring(),
                                  block_rows, block_cols, num_block_cols);

                        if (idx2 < idx1)
                            std::swap(idx1, idx2);

                        const int row = idx1;
                        const int col = idx2;

                        if (row < 0 || row >= ROWS || col < 0 || col >= COLS)
                            continue;

                        new_val += grid_get(grid, row, col, COLS);
                    }

                    // Map to rotated output bin
                    Bin out_bin = bin;
                    out_bin.view_num()           = (num_views - 1) - view;
                    out_bin.tangential_pos_num() = (min_tp + max_tp) - tp;

                    // If mapping from (seg,view,ax,tp) → out_bin is 1–1,
                    // we can just assign instead of accumulating.
                    float prev = pd_mem->get_bin_value(out_bin);
                    out_bin.set_bin_value(prev + new_val);
                    pd_mem->set_bin_value(out_bin);
                }
            }
        }
    }
}




// ---------------------------------------------------------------------------
// main
// ---------------------------------------------------------------------------

int main(int argc, char** argv)
{
    if (argc < 4) {
        std::cerr << "Usage: " << argv[0] << " input.hs simset_output.bin\n";
        return EXIT_FAILURE;
    }

    const std::string in_sino     = argv[1];
    const std::string simset_path = argv[2];
    const std::string output_name = argv[3];
    const int number_bins = std::stoi(argv[4]);

        // Match Python constants

    ROWS         = number_bins;
    COLS         = number_bins;

    shared_ptr<ProjData> pd_disk = ProjData::read_from_file(in_sino);

    auto exam_info_sptr = pd_disk->get_exam_info_sptr();
    auto pinfo          = pd_disk->get_proj_data_info_sptr();

        split_simset_grids_streaming(
        simset_path,
        "grid0_unscattered.f32",
        "grid1_scattered.f32");

    std::vector<float> grid0 = load_grid_to_memory("grid0_unscattered.f32", ROWS, COLS);
    std::cout << "Grid0 [0,0] = " << grid_get(grid0, 0, 0, COLS) << "\n";

    auto scanner = pinfo->get_scanner_ptr();

    // Optionally inspect a value
    SimsetGridFile sim("grid0_unscattered.f32");
    std::cout << "Grid0 [0,0] = " << sim.get(0,0) << "\n";


    const int block_rows = scanner->get_num_axial_crystals_per_block();  // number of axial crystals per block
    const int block_cols     = scanner->get_num_transaxial_crystals_per_block();  // number of tangential crystals per block
        // number of blocks tangentially per ring (STIR ring)
    const int dets_per_ring = scanner->get_num_detectors_per_ring();  
    const int num_rings = scanner->get_num_rings();

    const int num_block_cols = dets_per_ring / block_cols;

    // Create an empty in-memory projection data with the same geometry
    auto pd_mem_sptr =
    std::make_shared<ProjDataInMemory>(exam_info_sptr, pinfo, /*initialise_with_0=*/true);

    // Now use pd_mem_sptr from here on


    if (!scanner)
        throw std::runtime_error("ProjData has no Scanner info.");

    const auto geom = scanner->get_scanner_geometry();

    if (geom == "Cylindrical")
    {
        auto info_cyl =
            std::dynamic_pointer_cast<const ProjDataInfoCylindricalNoArcCorr>(pinfo);
        if (!info_cyl)
            throw std::runtime_error(
                "Geometry is Cylindrical but cast to "
                "ProjDataInfoCylindricalNoArcCorr failed.");

        overwrite_projdata_with_simset_impl(
            pd_mem_sptr, info_cyl, grid0, num_rings,
            /*use_scatter=*/false, block_rows, block_cols, num_block_cols);
    }
    else if (geom == "BlocksOnCylindrical")
    {
        auto info_blocks =
            std::dynamic_pointer_cast<const ProjDataInfoBlocksOnCylindricalNoArcCorr>(pinfo);
        if (!info_blocks)
            throw std::runtime_error(
                "Geometry is BlocksOnCylindrical but cast to "
                "ProjDataInfoBlocksOnCylindricalNoArcCorr failed.");

        overwrite_projdata_with_simset_impl(
            pd_mem_sptr, info_blocks, grid0, num_rings,
            /*use_scatter=*/false, block_rows, block_cols, num_block_cols);
    }
    else
    {
        throw std::runtime_error(
            "Unsupported scanner geometry; STIR does not provide "
            "get_all_det_pos_pairs_for_bin() for this geometry.");
    }




    //overwrite_projdata_with_simset(pd_mem_sptr,
    //                           info_noarc,
     //                          sim,
      //                         num_rings,
       //                        /*use_scatter=*/false,
        //                       block_rows,
         //                      block_cols,
          //                     num_block_cols);

    // If you also want a version for scattered, you could write to another ProjData,
    // or do a second pass with use_scattered_grid=true.

    // TODO: write pd back out to disk if needed, e.g.
    // pd->write_to_file("rebinned.hs");
    pd_mem_sptr->write_to_file(output_name);

    return EXIT_SUCCESS;
}
