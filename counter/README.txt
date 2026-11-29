T(20) exact CPU counter and Apple M4 benchmarks

Build
  sh build.sh
The bundle includes the original nauty 2.9.3 source and requires the Boost
multiprecision headers and a C++17 compiler. On Homebrew the command used was
  BOOST_INCLUDE=/opt/homebrew/include sh build.sh

Exact calculation
  nauty2_9_3/genposetg 11 t q m 0 4096 | chain_run/remaining_rank pair 17 6 11
This evaluates shard zero of 4096 for the pair term with 11-point parents.
For complete coverage, iterate shard IDs from zero through 4095 at each
parent size from 7 through 11 inclusive. Use pipefail in the invoking shell
and sum each successful shard once. One fixed route per full ordered
profile applies across the dataset. Combining partials made under different
rank-deletion policies can double-count or omit contributions. For the chain
term use mode chain at the same five parent sizes. Combine exact shard
numerators for each parent size and divide by the shared denominator.
For W6 and W7, run speedups/canonical_layer 17 6 on the 11-point stream and
speedups/canonical_layer 17 7 on the 10-point stream, respectively. Add the
integer count field from every successful shard in each stream. The known
offset already incorporates chain lengths 11 through 17.

  T(20) = 2056724075638691818203619612070685069974714
          + 1140 * (W6 + W7 + C6_through_10 + A).

How the rank count works
The rank of a point is the length of the longest chain ending there.
Deleting entire ranks preserves the other ranks in their original order
after renumbering. Each surviving point has a predecessor chain witnessing
every earlier rank. The frozen policy chooses exactly one pair of ranks per
profile. The two ranks can have one or more surviving ranks between them.
For each inserted point, specify its down-set and up-set on the parent
and its three-maxima color. A surviving point between a lower and an upper
insertion forces their order. When no surviving point forces the order, the
optional relation is permitted exactly when the down-sets, up-sets and
colors satisfy their inclusions. In that case both choices are counted.
Each inserted point needs an immediate preceding-rank witness. Each
following surviving rank must be covered by inserted predecessors.

The packed masks reduce optional-order eligibility to a subset test. In the
adjacent case an upper point also needs a lower predecessor. Consequently
its parent down-set has to contain the lower point's preceding-rank witness.
The production filter applies this necessary condition to both attachment
pools. For upper layers of one through three points, specialized transfers
use incidence bitsets or a compact table of lower-subset counts. For two
specified upper types, one lower point has q + g1 + g2 + g12 choices. The
two-column intersection term counts placements on which both optional
relations can be selected. Raising this sum to the lower width counts the
labeled lower layer. Inclusion-exclusion enforces the neighboring rank
witnesses. Other workloads use sums over sorted attachment tuples with a
cache for the last two points. Surviving automorphism and coloring weights
and the two factors for allocating label sets are applied in the driver.

Verification and benchmark files
  bench/routes.csv gives all 340 target routes and identifies the 13 that
  retain the previous kernel and deletion policy. Gap indices address the
  surviving parent's ordered ranks. Equal gap indices indicate adjacency.
  bench/per-profile.csv and bench/model.json report projected reference
  core-hours. bench/complete-targets.csv contains complete, matched 17-point
  profile totals and wall times. They were chosen for tractable complete before/after runs. Their timings
  are illustrative, and are not used to extrapolate the total. Graph generation occurred before each timer.

  Run sh bench/replay.sh after building to rebuild the benchmark executables
  and time the final samples. Python 3.10 or newer can also run
    python3 bench/check_small.py
    python3 bench/result_model.py
  The latter reconstructs the published estimates from the saved original
  observations. Replay files use a separate prefix so the original timings
  are preserved. Compare timings on the same host for cloud calibration.

Projection method
Exact canonical parent populations weight the measured time per parent.
The final counter uses 327 revised profiles. For the 26 expensive revised
profiles, the initial detailed timing sampled 16 or 32 parents. A confirmation
panel uses fresh parents for the previously most expensive subset. Upper-pair
profiles in these panels time every coloring and sum its answer. For the
others every coloring is classified into a logarithmic work bucket, then
uniformly sampled within the bucket and weighted by its population. For a
large generic moment, timing measures sampled windows of fixed prefixes and
expands them by their exact counts. The other 301 revised profiles use a
separate parent and coloring timing sample. The 13 prior routes retain the
old time estimates. Width and chain terms also retain their earlier estimates.

The two panel sensitivities in model.json change the parent sample for the
high-cost profiles only. They do not include uncertainty in the prior
baseline, unmeasured tails, cloud throughput, generation, scheduling,
retries, or sustained thermal behavior. Neither estimate is a confidence
interval. Physical-core server estimates assume the M4 per-core rate and
80 percent effective utilization. No cloud instance was rented for this
optimization.

The benchmark fixtures and timings behind the revised forecast are in
bench/refined*, bench/confirm* and bench/minor*. The prior.csv file contains
the previous per-profile estimates. Per-profile hours include attachment
packing. The exact canonical driver additionally reads and filters graphs
and recovers their automorphism weights. These stream and scheduling costs
were not timed over the full calculation. The Mac wall estimate uses a fresh
ten-worker calibration on two mixes of complete target coloring kernels for
the pair branch and the archived 3.235 equivalent workers for the remaining
chain and width work.
To rerun the paired complete-profile timings on the final packaged counters,
pass one or more profiles to bench/paired_target.py, for example
  python3 bench/paired_target.py 5-1-1-5-5 5-5-1-1-5
The script generates all required parents for both rank choices and checks
both integer totals against the saved exact result.
