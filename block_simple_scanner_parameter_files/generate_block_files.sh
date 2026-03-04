#!/bin/bash

read -p "Enter path: " path

sed -i "s|PATH|$path|g" block_tomograph.rec block_params.rec block_ring_params_22.rec