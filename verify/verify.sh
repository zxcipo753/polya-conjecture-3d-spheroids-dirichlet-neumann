#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE
out=$(mktemp -d)
cleanup() {
    for src in phase rows obphase oblate; do
        if test -f "$out/$src"; then rm "$out/$src"; fi
    done
    rmdir "$out"
}
trap cleanup EXIT
for src in phase rows obphase; do
    clang++ -O2 -std=c++17 -Wall -Wextra -Wformat -fsanitize=undefined -fno-sanitize-recover=all "$src.cpp" -o "$out/$src"
done
for mode in 0 1 2; do "$out/phase" "$mode" 24; done
"$out/obphase" 0 175 325 400
python3 margins.py
"$out/rows" D 256 2 40 18
"$out/rows" N 256 2 48 18
"$out/rows" B 512 48 96 15
clang++ -DMESH=4 -O3 -std=c++17 -Wall -Wextra -Wformat -fsanitize=undefined -fno-sanitize-recover=all oblate.cpp -o "$out/oblate"
"$out/oblate" 512 8
printf '%s\n' 'PASS spheroid checks'
