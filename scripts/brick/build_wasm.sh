#!/usr/bin/env bash
# Build a brick program for Node with Emscripten. Needs em++ on the path.
# Usage: build_wasm.sh OUTPUT.js SOURCE.cpp
set -euo pipefail
cd "$(dirname "$0")/../.."
output=$1 source=$2
objects=$(mktemp -d)
trap 'rm -rf "$objects"' EXIT
export EMCC_CORES=4 BINARYEN_CORES=4
printf '%s\n' "$source" src/core/{brick,brick_reader,brick_solver,field,oracle}.cpp |
    xargs -P 4 -I{} sh -c 'em++ -std=c++17 -O3 -msimd128 -fexceptions -ffp-contract=off \
        -Iinclude -Isrc/apps -c "$1" -o "$2/$(basename "$1" .cpp).o"' _ {} "$objects"
em++ -O3 -fexceptions "$objects"/*.o -sALLOW_MEMORY_GROWTH -sNODERAWFS -sEXIT_RUNTIME -o "$output"
