#!/usr/bin/env python3
"""Rebuild the paper's offset and check the production routes and reported totals.

Inputs: an extracted, built t20-rank-optimization.zip, T20-verification.zip,
and a checkout of Rafael-Ayala/posets-and-topologies-19 at
704b5eab45ded166ed8fbfa4ed3de81b5eed5ee5. Run with Python 3.9 or later.

    python3 verify_t20_paper.py --counter counter --ledger T20-verification.zip --ayala posets-and-topologies-19

Build the extracted counter with sh build.sh and Boost's multiprecision headers.
The ledger archive includes a separate verify_archive.py for checking every receipt.
"""

import argparse
import csv
import json
import math
import re
import subprocess
import zipfile
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
from itertools import product
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def supporting_terms(ayala):
    with (ayala / "data/moments.csv").open() as stream:
        rows = {int(r["m"]): r for r in csv.DictReader(stream)}
    posets = {m: int(r["G_m_0"]) for m, r in rows.items() if m <= 16}
    posets.update({
        17: 122152541250295322862941281269151,
        18: 241939392597201176602897820148085023,
        19: 646099441937791106493755218560442089979,
    })
    moments = {0: 1, 16: int(rows[16]["G_m_4"])}
    totals = {}
    for line in (ayala / "data/d_histograms.txt").read_text().splitlines():
        heading = re.fullmatch(r"d-histogram for n=(\d+):", line)
        entry = re.fullmatch(r"\s*d=(\d+): (\d+)", line)
        if heading:
            size = int(heading[1])
            moments[size] = totals[size] = 0
        elif entry:
            ideals, count = map(int, entry.groups())
            moments[size] += count * ideals ** (20 - size)
            totals[size] += count
    require(totals == {n: posets[n] for n in range(1, 16)}, "incomplete antichain histograms")
    stirling = [1] + [0] * 20
    for n in range(1, 21):
        for j in range(n, 0, -1):
            stirling[j] = j * stirling[j] + stirling[j - 1]
        stirling[0] = 0
    non_t0 = sum(stirling[j] * posets[j] for j in range(20))
    known = non_t0 + 210 * posets[19] + sum(
        (-1)**k * math.comb(k-1, 3) * math.comb(20, k) * moments[20-k]
        for k in range(4, 21)
    )
    return known, non_t0


def verify_routes(counter):
    expected = {s for h in range(1, 6) for s in product(range(1, 6), repeat=h) if sum(s) == 17}
    seen = set()
    documented = Counter()
    separated = different_size = 0
    with (counter / "bench/routes.csv").open() as stream:
        for row in csv.DictReader(stream):
            shape = tuple(map(int, row["shape"].split("-")))
            require(shape in expected and shape not in seen, f"unexpected or duplicate profile {shape}")
            seen.add(shape)
            lower, upper = int(row["lower_gap"]), int(row["upper_gap"]) + 1
            a, b = int(row["a"]), int(row["b"])
            require(0 <= lower < upper < len(shape) and (shape[lower], shape[upper]) == (a, b),
                    f"invalid deletion route {shape}")
            require(7 <= 17 - a - b <= 11, f"invalid parent size for {shape}")
            surviving = [w for i, w in enumerate(shape) if i not in (lower, upper)]
            parent_code = sum(w * 6**i for i, w in enumerate(surviving))
            require(parent_code == int(row["parent_profile_code"]), f"parent lookup key for {shape}")
            require(row["backend"] in {"split", "previous"}, f"unknown backend for {shape}")
            documented[parent_code, a, b, lower, upper-1, row["backend"] == "split"] += 1
            separated += upper != lower + 1
            different_size += a + b != max(x + y for x, y in zip(shape, shape[1:]))
    require(seen == expected, "missing production profiles")
    header = (counter / "chain_run/routes.hpp").read_text()
    compiled = Counter()
    initializer = r"rows\[(\d+)\]\.push_back\(\{(\d+),(\d+),(\d+),(\d+),(true|false)\}\);"
    for *fields, flag in re.findall(initializer, header):
        compiled[(*map(int, fields), flag == "true")] += 1
    require(compiled == documented, "production C++ route table differs from routes.csv")
    print(f"Routes: {len(seen)} profiles, {separated} separated pairs, "
          f"{different_size} parent sizes differ from largest-adjacent deletion.")


def counter_fields(command, records):
    result = subprocess.run(command, input=b"".join(records), stdout=subprocess.PIPE, check=True)
    return {key: int(value) for key, value in (line.split() for line in result.stdout.decode().splitlines())}


def rebuild_offset_terms(counter, workers):
    populations = (1, 1, 2, 5, 16, 63, 318, 2045, 16999, 183231)
    total = 0
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for m, expected in enumerate(populations):
            records = []
            if m:
                records = subprocess.check_output(
                    [counter / "nauty2_9_3/genposetg", str(m), "t", "q"]
                ).splitlines(keepends=True)
                require(len(records) == expected, f"parent population for size {m}")
            shards = [records[i::workers] for i in range(min(len(records), workers))] if m else [[]]
            width = 17 - m
            layer = [counter / "speedups/canonical_layer", "17", str(width)]
            rows = list(pool.map(lambda shard: counter_fields(layer, shard), shards))
            require(sum(r["parents"] for r in rows) == len(records), f"layer stream for size {m}")
            value = sum(r["count"] for r in rows)
            print(f"L_{width} = {value}", flush=True)
            total += value
            if m <= 6:
                chain = [counter / "chain_run/remaining_rank", "chain", "17", "6", str(m)]
                row = counter_fields(chain, records)
                require(row["parents"] == expected and row["denominator"] == 60**width,
                        f"chain stream for size {m}")
                value, remainder = divmod(row["numerator"], row["denominator"])
                require(remainder == 0, f"nonintegral chain subtotal for size {m}")
                print(f"C_{m} = {value}", flush=True)
                total += value
    return total


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counter", type=Path, required=True)
    parser.add_argument("--ledger", type=Path, required=True)
    parser.add_argument("--ayala", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    require(args.workers >= 1, "workers must be positive")
    with zipfile.ZipFile(args.ledger) as archive:
        report = json.loads(archive.read("result.json"))
    verify_routes(args.counter)
    known, non_t0 = supporting_terms(args.ayala)
    initial = rebuild_offset_terms(args.counter, args.workers)
    require(known + 1140 * initial == int(report["offset"]), "reconstructed offset disagrees with ledger")
    require(report["factor"] == 1140 and set(report["terms"]) == {"width6","width7","pair","chain"},
            "unexpected final assembly")
    colored = initial + sum(map(int, report["terms"].values()))
    topologies = known + 1140 * colored
    require(topologies == int(report["T20"]), "total disagrees with ledger")
    small = {1: 7, 5: 2816707, 7: 21724257583}
    primes = (2, 3, 5, 7, 11, 13, 17)
    for p in primes:
        require(colored % p == small[1 + 16 % (p - 1)] % p, f"colored congruence modulo {p}")
    print(f"K = {known}\nF_0 = {initial}\nF(17) = {colored}\nP(20) = {topologies - non_t0}\nT(20) = {topologies}")
    print(f"All seven direct congruences pass modulo {math.prod(primes)}.")


if __name__ == "__main__":
    main()
