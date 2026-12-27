#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
out=${1:-build-live}
mkdir -p "$out/site"
cp -R docs/live/. "$out/site/"
mkdir -p "$out/site/explorer"
cp -R docs/demo/. "$out/site/explorer/"
sources=(src/core/{allocation,field,precision,surface}.cpp)
flags=(-std=c++17 -O3 -ffp-contract=off -Iinclude -DSDF_USE_AVX2_DISPATCH=0 -DSDF_USE_SSE2=0)
export EMCC_CORES=3 BINARYEN_CORES=3
em++ "${flags[@]}" -fexceptions "${sources[@]}" src/apps/live.cpp \
    -sMODULARIZE -sEXPORT_NAME=LiveSolver -sENVIRONMENT=worker -sFILESYSTEM=0 \
    -sALLOW_MEMORY_GROWTH -sEXPORTED_FUNCTIONS=_malloc,_free \
    -sEXPORTED_RUNTIME_METHODS=HEAPU8,HEAPF64,UTF8ToString \
    -o "$out/site/solver.js"
if [[ ${2:-} == --check ]]; then
    "${CXX:-c++}" "${flags[@]}" "${sources[@]}" tests/live_native.cpp -o "$out/native"
    node tests/live.cjs "$out"
fi
