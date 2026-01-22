cmake_minimum_required(VERSION 3.16)
project(Sinogram_to_crystal_pair LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(MSVC)
  add_compile_options(/W4)
else()
  add_compile_options(-Wall -Wextra -Wpedantic)
endif()

# --- Executables ---


# New mini script
add_executable(Sinogram_to_crystal_pair Sinogram_to_crystal_pair_all.cpp)
add_executable(Sinogram_to_crystal_pair_par Sinogram_to_crystal_pair_all_parallel.cpp)

# --- STIR ---

find_package(STIR REQUIRED CONFIG)

find_package(OpenMP REQUIRED)
if (OpenMP_CXX_FOUND)
    target_link_libraries(Sinogram_to_crystal_pair_par PRIVATE OpenMP::OpenMP_CXX)
endif()

if(TARGET STIR::stir)
  message(STATUS "Linking against imported target STIR::stir")
  target_link_libraries(${PROJECT_NAME}          PRIVATE STIR::stir)
  target_link_libraries(Sinogram_to_crystal_pair PRIVATE STIR::stir)
  target_link_libraries(Sinogram_to_crystal_pair_par PRIVATE STIR::stir)
elseif(TARGET stir)
  message(STATUS "Linking against target 'stir'")
  target_link_libraries(${PROJECT_NAME}          PRIVATE stir)
  target_link_libraries(Sinogram_to_crystal_pair PRIVATE stir)
  target_link_libraries(Sinogram_to_crystal_pair_par PRIVATE stir)
elseif(DEFINED STIR_LIBRARIES)
  message(STATUS "Linking using STIR_LIBRARIES variable: ${STIR_LIBRARIES}")
  target_link_libraries(${PROJECT_NAME}          PRIVATE ${STIR_LIBRARIES})
  target_link_libraries(Sinogram_to_crystal_pair PRIVATE ${STIR_LIBRARIES})
  target_link_libraries(Sinogram_to_crystal_pair_par PRIVATE ${STIR_LIBRARIES})

  if(DEFINED STIR_INCLUDE_DIRS)
    target_include_directories(${PROJECT_NAME}          PRIVATE ${STIR_INCLUDE_DIRS})
    target_include_directories(Sinogram_to_crystal_pair PRIVATE ${STIR_INCLUDE_DIRS})
    target_include_directories(Sinogram_to_crystal_pair_par PRIVATE ${STIR_INCLUDE_DIRS})

  endif()

else()
  message(FATAL_ERROR
    "STIR was found, but no usable target or variables were exported.
Check your STIR installation or STIRConfig.cmake."
  )
endif()
