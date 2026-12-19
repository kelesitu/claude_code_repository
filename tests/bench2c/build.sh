#!/bin/bash
# Convert the b_*.m kernels (Aşama 2c) with ipc_c (Octave), build gen.so against
# build/libmrt.so and the bench driver. Usage: tests/bench2c/build.sh [outdir]
# then: <outdir>/bench <outdir>/gen.so [n] [reps] [kernel]
set -e
R=$(cd "$(dirname "$0")/../.." && pwd)
D=$R/tests/bench2c
O=${1:-$R/build/bench2c}
mkdir -p "$O"
F=$(ls "$D"/b_*.m | sed "s/.*/'&'/" | paste -sd, -)
octave-cli --no-gui -q --eval "addpath('$R/matlab/faz1'); ipc_c({$F}, 'Out', '$O/gen.c');"
gcc -O2 -shared -fPIC -std=c99 -I"$R/mrt/include" -I"$R/mrt/src" "$O/gen.c" -o "$O/gen.so" -L"$R/build" -lmrt -Wl,-rpath,"$R/build"
gcc -O2 -std=c99 -D_POSIX_C_SOURCE=200809L -I"$R/mrt/include" "$D/bench.c" -o "$O/bench" -L"$R/build" -lmrt -l:libopenblas64.so.0 -ldl -lm -Wl,-rpath,"$R/build"
echo "$O/bench $O/gen.so"
