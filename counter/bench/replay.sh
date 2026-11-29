#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
compiler=${CXX:-c++}
for name in time strat calibrate; do
    "$compiler" -std=c++17 -O3 -march=native ${BOOST_INCLUDE:+-I"$BOOST_INCLUDE"} "bench/$name.cpp" -o "bench/$name"
done
"$compiler" -std=c++17 -O3 -march=native -Inauty2_9_3 ${BOOST_INCLUDE:+-I"$BOOST_INCLUDE"} \
    bench/check.cpp nauty2_9_3/nauty.a -o bench/check
cd bench
./strat 72153 4 12 < refined-inputs.txt > replay-refined.log
./strat 232783 5 12 < confirm-inputs.txt > replay-confirm.log
./time 392871 16 8 0 < minor-inputs.txt > replay-minor.log
