T(20) color-summed chain prototype
=================================
Overlay the chain_run directory onto the uploaded t20-h100-benchmark archive.
The only modified existing header is model.hpp (optional skip of color generation).
The other files are new. remaining_summed.cpp is a proposed integration, NOT a
validated distributed production run. It retains the original pair path and
shard normalization. It has not been built against nauty in this environment.

Build standalone comparison harnesses from the overlaid archive root:
  c++ -O3 -std=c++17 -march=native -DT20_STANDALONE chain_run/sum_test.cpp -o sum_test
  c++ -O3 -std=c++17 -march=native -DT20_STANDALONE chain_run/stream_sum_test.cpp -o stream_sum_test
  ./sum_test 1 < results/match_cases.txt
Mode 1 compares all coloring representatives with their exact weights on the
same CPU. Mode 0 evaluates the new algorithm only. For stream_sum_test, mode 2
compares the compiled summed algorithm; mode 3 disables twin symmetry as a check.
Input format: case_id chain_length rank_width_limit predecessor_masks...

To build the proposed production integration, after installing nauty according
to the uploaded archive's BUILD.txt, run in chain_run:
  sh build.sh remaining_summed
Check all small cases against verify_remaining.py (change ./remaining to
./remaining_summed in a copy), compare full canonical shards against the old
implementation, and test independent modular checks before large runs.

Mathematics: for a chain x_1<...<x_h, let D_i be its parent predecessors
and J_i the complement of its parent successors. Each of the three new
maxima has an order ideal of Q and covers a prefix of the chain. When a
color ends at boundary i, its ideal lies in [D_i,J_{i+1}]. Include D_0=0
and J_{h+1}=Q. To enforce covering all parent vertices, inclusion-exclusion
over missing maximal parent vertices is sufficient. If S is missing,
replace J by J\S. Precompute W(D,J) = # parent ideals in [D,J]. If a colors
are still active and b survive the boundary, multiply by binom(a,b)*W^(a-b).
Require b>=1 through the chain, and multiply by W(D_h,Q\S)^b at the end.
This preserves the archive's weighted chain reinsertion normalization.
The streamed variant first sums over J_old <= J_new at fixed D_old,
then applies the three-state color transition, then sums over D_old <= D_new.
It also groups missing sets by structural twin permutations and canonically
merges states under the subgroup stabilizing S.

Arithmetic: unsigned 128-bit modular arithmetic is exact for the final
nonnegative per-parent weighted count when the conservative bound in
check_sum_bound fits. Intermediate cancellation modulo 2^128 is permitted.
This bound ignores parent comparabilities and counts possible prefix lengths,
relations of each parent vertex to the chain and its nonempty color, with
chain normalization weight at most den^h. Shard totals still use cpp_int.

Validation: both evaluators agreed on 72 complete small weighted cases with
the archive's independent Python reference, and the compiled summed evaluator
agreed with full-color native evaluations of three target-size parents (see
matched_full.log). Streamed and compiled summed evaluators agreed on ten
real GPU-fixture parents tested. Additional real-parent timings do NOT all
have independently checked full weighted answers. No CUDA run was performed.

Projection: 79 parents across 39 archive strata, 45,237,449 of 46,348,504
parents represented by those strata. The sum of sampled mean full-parent
runtime times population is approximately 555 local CPU core-hours. Archive
optimized CPU forecast for the same strata: 71,675 reference (M4) core-hours.
Unsampled groups still account for 4,617 archive reference core-hours. These
are different CPU units; do not interpret their ratio as a controlled same-CPU
speedup. Sample counts are small (1-3 per stratum), selected from archive
parents; no confidence interval or sustained cluster throughput is established.
Timings are prep + counting, exclude generator and shard orchestration.
Local CPU: AMD EPYC 9V74 virtualized, 4 effective CPU quota; one test thread.
