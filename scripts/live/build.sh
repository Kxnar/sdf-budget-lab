#!/usr/bin/env bash
# Build the live page. With --check, also build the native decoder and run the checks.
set -euo pipefail
cd "$(dirname "$0")/../.."
out=${1:-build-live}
check=${2:-}
jobs=4
mkdir -p "$out/site/explorer" "$out/site/fields" "$out/objects"
cp -R docs/live/. "$out/site/"
cp -R docs/demo/. "$out/site/explorer/"
core=(src/core/{allocation,brick,brick_solver,field,oracle,precision,surface}.cpp)
flags="-std=c++17 -O3 -ffp-contract=off -Iinclude -DSDF_USE_AVX2_DISPATCH=0 -DSDF_USE_SSE2=0"
native=${CXX:-c++}

# Print one compiler command per source file, then run them side by side.
commands() {
    local kind=$1 compiler=$2 source
    shift 2
    for source in "$@"; do
        echo "$compiler $flags -c $source -o $out/objects/$kind-$(basename "$source" .cpp).o"
    done
}
{
    commands wasm "em++ -msimd128 -fexceptions" "${core[@]}" src/apps/live.cpp
    commands native "$native -Wall" "${core[@]}" src/apps/live_fields.cpp
    if [[ $check == --check ]]; then
        commands native "$native -Wall" tests/live_native.cpp
    fi
} | xargs -P "$jobs" -L1 env
library=()
for source in "${core[@]}"; do
    library+=("$out/objects/native-$(basename "$source" .cpp).o")
done

# The fields for the built-in objects take about a minute. They depend only on this
# program, so an ordinary build keeps them while it is unchanged. A check makes them again.
"$native" "$out/objects/native-live_fields.o" "${library[@]}" -o "$out/live_fields.new"
if [[ $check == --check ]] || ! cmp -s "$out/live_fields.new" "$out/live_fields"; then
    rm -f "$out/live_fields" "$out"/site/fields/*.bin
fi
fields() {
    if [[ ! -f $out/live_fields ]]; then
        # Longest first.
        printf '%s\n' knot spring cube gear ring orbits |
            xargs -P $((jobs - 1)) -L1 "$out/live_fields.new" "$out/site/fields"
        cp "$out/live_fields.new" "$out/live_fields"
    fi
}
fields &

EMCC_CORES=1 BINARYEN_CORES=1 em++ -O3 -msimd128 -fexceptions "$out"/objects/wasm-*.o \
    -sMODULARIZE -sEXPORT_NAME=LiveSolver -sENVIRONMENT=worker -sFILESYSTEM=0 \
    -sALLOW_MEMORY_GROWTH -sEXPORTED_FUNCTIONS=_malloc,_free \
    -sEXPORTED_RUNTIME_METHODS=HEAPU8,HEAPF64,UTF8ToString \
    -o "$out/site/solver.js"
wait $!
if [[ $check == --check ]]; then
    "$native" "$out/objects/native-live_native.o" "${library[@]}" -o "$out/native"
    node tests/live_pace.mjs "$out/site"
    node tests/live.cjs "$out"
fi
