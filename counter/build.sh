#!/bin/sh
set -eu
cd "$(dirname "$0")"
if [ ! -d nauty2_9_3 ]; then
    tar -xzf nauty-2.9.3.tgz
fi
if [ ! -f nauty2_9_3/nauty.a ] || [ ! -x nauty2_9_3/genposetg ]; then
    (cd nauty2_9_3 && ./configure && make -j4 genposetg nauty.a)
fi
for program in chain_run/remaining_rank chain_run/exact_profile speedups/canonical_layer; do
    "${CXX:-c++}" -O3 -std=c++17 -march=native -Inauty2_9_3 ${BOOST_INCLUDE:+-I"$BOOST_INCLUDE"} \
        "$program.cpp" nauty2_9_3/nauty.a -o "$program"
done
