T(20) experimental exact counting project

Status: NOT a completed T(20) calculation.
Known offset K = 2029426606645804292970220526846582938956254
F(17), largest rank layer >=9 = 3542519290815800384304986909554372369
T(20) = 2033465078637334305408328211923474923456914 + 1140 * F(17, largest rank layer <=8).

three_maxima_layer.cpp: optimized CPU single-layer kernel. Compile with g++ -std=c++17 -O3 -march=native three_maxima_layer.cpp -o three_maxima_layer (Boost headers required). CLI: n min_w [max_w] [first_parent_layer_size]. To reproduce the partial run: ./three_maxima_layer 17 9 17.
three_maxima_reference.py: exact three-case reference implementation (single layer, longest chain, adjacent layers); not production-scale. Run python three_maxima_reference.py for small-case checks. Requires chain_insert_reference.py in the same directory.
rank_layer_count.cpp: uncolored rank-layer counter.
CSV files: exact computed partial counts.

Published moment data used for K: https://github.com/Rafael-Ayala/posets-and-topologies-19/blob/main/data/moments.csv and data/d_histograms.txt.
