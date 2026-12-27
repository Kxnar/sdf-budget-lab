#!/usr/bin/env bash
# Build the live page. With --check, also build the native reference and run the checks.
set -euo pipefail
cd "$(dirname "$0")/../.."
out=${1:-build-live}
jobs=4
mkdir -p "$out/site/explorer" "$out/objects"
cp -R docs/live/. "$out/site/"
cp -R docs/demo/. "$out/site/explorer/"
core=(src/core/{allocation,brick,field,oracle,precision,sparse_precision,surface}.cpp)
flags="-std=c++17 -O3 -ffp-contract=off -Iinclude -DSDF_USE_AVX2_DISPATCH=0 -DSDF_USE_SSE2=0"
export EMCC_CORES=$jobs BINARYEN_CORES=$jobs

# Print one compiler command per source file, then run them side by side.
commands() {
    local kind=$1 compiler=$2 source
    shift 2
    for source in "$@"; do
        echo "$compiler $flags -c $source -o $out/objects/$kind-$(basename "$source" .cpp).o"
    done
}
{
    commands wasm "em++ -fexceptions" "${core[@]}" src/apps/live.cpp
    if [[ ${2:-} == --check ]]; then
        commands native "${CXX:-c++} -Wall" "${core[@]}" tests/live_native.cpp
    fi
} | xargs -P "$jobs" -L1 env

em++ -O3 -fexceptions "$out"/objects/wasm-*.o \
    -sMODULARIZE -sEXPORT_NAME=LiveSolver -sENVIRONMENT=worker -sFILESYSTEM=0 \
    -sALLOW_MEMORY_GROWTH -sEXPORTED_FUNCTIONS=_malloc,_free \
    -sEXPORTED_RUNTIME_METHODS=HEAPU8,HEAPF64,UTF8ToString \
    -o "$out/site/solver.js"
if [[ ${2:-} == --check ]]; then
    "${CXX:-c++}" "$out"/objects/native-*.o -o "$out/native"
    node tests/live.cjs "$out"
fi
