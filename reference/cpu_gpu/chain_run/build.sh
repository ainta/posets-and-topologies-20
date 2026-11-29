#!/bin/sh
set -eu
compiler=${CXX:-c++}
for name in "$@"; do
 "$compiler" -std=c++17 -O3 -march=native -I../nauty2_9_3 ${BOOST_INCLUDE:+-I"$BOOST_INCLUDE"} "$name.cpp" ../nauty2_9_3/nauty.a -o "$name"
done
