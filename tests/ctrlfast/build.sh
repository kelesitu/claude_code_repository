#!/bin/bash
# Convert the cf_*.m test functions with ipc_c (Octave) and build gen.so
# against build/libmrt.so. Usage: tests/ctrlfast/build.sh [outdir]
set -e
R=$(cd "$(dirname "$0")/../.." && pwd)
D=$R/tests/ctrlfast
O=${1:-$R/build/ctrlfast}
mkdir -p "$O"
octave-cli --no-gui -q --eval "addpath('$R/matlab/faz1'); f = {'cf_ctor','cf_ops','cf_an','cf_more'}; f = cellfun(@(x) ['$D/' x '.m'], f, 'UniformOutput', false); ipc_c(f, 'Out', '$O/gen.c');"
gcc -O2 -shared -fPIC -I"$R/mrt/include" -I"$R/mrt/src" "$O/gen.c" -o "$O/gen.so" -L"$R/build" -lmrt -Wl,-rpath,"$R/build"
echo "$O/gen.so"
