# Labeled partial orders and topologies on 20 points

This repository accompanies Sunghyeon Jo’s enumeration of labeled partial orders and topologies on 20 points. The Stirling transform converts the partial-order count into the topology count.

| Quantity | Count |
| --- | ---: |
| Labeled partial orders, also labeled T₀ topologies, P(20) | 2318349898859360533546006682188851320190219 |
| Labeled topologies, T(20) | 2444993644239788020763559347254270305422234 |
| Intermediate labeled colored posets, F(17) | 364532489117529585783630544217269619707 |

The [paper](paper/main.pdf) gives the counting argument. The [complete profile comparison](data/profile-1-5-2-4-5.txt) reproduces the seven- and eight-point parent sums in Section 3.2. The [LaTeX source](paper/main.tex), [result](data/T20-result.json), and [verification archive](data/T20-verification.zip) are included. All commands below start in the repository root. Verification and replay run locally without cloud credentials.

## 1. Verify the recorded result

Python 3.9 or later is sufficient for this step.

```sh
python3 scripts/verify_archive.py data/T20-verification.zip
```

The verifier reads 35,052 checkpoint receipts covering 280,412 tasks, checks coverage of every parent interval, checks the saved Mac replays against the receipts, and verifies that each chain numerator divides exactly at its parent size. It independently adds the recorded contributions and prints T(20). The manifest and counter fingerprints are recorded in the result JSON.

## 2. Rebuild the counter and reproduce the inputs

Use a C++17 compiler with unsigned 128-bit integer support, the Boost multiprecision headers, a C compiler, make, and a POSIX environment. The counter bundles nauty 2.9.3. On Linux with the Boost headers on the normal include path, build with the first command. On macOS with Homebrew Boost, use the second.

```sh
sh counter/build.sh
# macOS with Homebrew Boost
BOOST_INCLUDE="$(brew --prefix boost)/include" sh counter/build.sh
```

Regenerate the five parent files in the exact order used in the final sweep. Allow about 1.3 GB for the generated files.

```sh
python3 scripts/make_parents.py
```

For each size from 7 through 11 the recipe is a single invocation of the bundled `genposetg SIZE t q`, in generator order. Each file is accepted only when its SHA-256 digest matches the archived manifest.

### Recompute the offset and check the production route table

```sh
git clone https://github.com/Rafael-Ayala/posets-and-topologies-19.git ayala-inputs
git -C ayala-inputs checkout --detach 704b5eab45ded166ed8fbfa4ed3de81b5eed5ee5
python3 scripts/verify_t20_paper.py --counter counter --ledger data/T20-verification.zip --ayala ayala-inputs
```

The script rebuilds the supporting constant K from Ayala’s antichain histograms and fourth moment on 16 points. It generates all ten single-level and seven longest-chain subtotals in F₀, checks the 340 deletion choices against the C++ table, and checks the seven prime congruences for F(17). Compare its output with the [recorded offset replay](data/offset-replay.txt).

### Recompute an individual group or the full sweep

```sh
python3 scripts/replay.py --group 142
python3 scripts/replay.py --all --workers 8 --progress-db replay.sqlite
```

The first command reruns eight tasks. The second reruns every group, compares each fresh task output with its recorded parent count, numerator, and denominator, and prints the verified total when all groups match. Choose the worker count for your hardware. Repeating the exact command resumes completed comparisons from its local database. A new database starts a fresh run. The original final sweep used four 96-core EC2 instances and took 6 h 12 min 56 s from first launch to the saved result.

### Compare two deletion rules on a complete profile

```sh
python3 counter/bench/paired_target.py 5-1-1-5-5
```

The reference chooses a largest consecutive pair of levels. Production fixes one pair for every ordered profile. Of the 340 eligible profiles, 202 use separated levels. A surviving point between new levels can force a comparison. In 179 profiles the two policies give different parent sizes, so family comparisons across policies should use profile totals. The paper’s Table 5 uses the [production choices](counter/bench/routes.csv).

## Evidence and scope

The [reference implementations](reference/) preserve the small-instance counting methods, selected CPU/GPU comparison material, and the earlier summed-chain prototype. The released counter files reproduce the contents of the production source archive. Its SHA-256 digest is `6895d4678b7e1a3062e1105181a85dee98b1ab0db49f21b8d906b840b2b0ec4d`. The [original byte-for-byte archive](https://github.com/ainta/posets-and-topologies-20/releases/download/v1.0.0/t20-rank-optimization.zip) is a release asset. The public verification archive preserves the production plan, receipts and replay records. Its compute-usage summary omits cloud resource identifiers.

Rafael Ayala independently obtained the same P(20) and T(20) by marking minimal elements. Section 3.3 of the revised manuscript recovers the total F(17) from his cubic moment G(17,3) and the lower moments shared by both computations. See [Ayala’s paper](https://arxiv.org/abs/2612.07927) and [version 2 of the accompanying manuscript](https://www.alphaxiv.org/abs/2611.labeled-partial-orders-topologies-20-pointsv2).

## Cite and build the paper

Citation metadata is in [CITATION.cff](CITATION.cff). The LaTeX source has an inline bibliography and requires no external figures. Use pdfLaTeX twice or run `tectonic paper/main.tex` to rebuild the PDF. The bundled nauty distribution retains its upstream license and attribution. See [nauty and Traces](https://pallini.di.uniroma1.it/).
