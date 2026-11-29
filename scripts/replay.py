"""Recompute selected or all manifest groups and compare the exact per-task outputs."""
import argparse
import hashlib
import itertools
import json
import os
import sqlite3
import zipfile
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path

from count_jobs import calculate
from make_parents import file_matches
from verify_archive import verify


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--group", type=int)
    selection.add_argument("--all", action="store_true")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--parents", type=Path, default=Path("parents"))
    parser.add_argument("--counter", type=Path, default=Path("counter"))
    parser.add_argument("--ledger", type=Path, default=Path("data/T20-verification.zip"))
    parser.add_argument("--progress-db", type=Path, help="resume successful comparisons for this ledger")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("workers must be positive")
    expected_total = verify(args.ledger)
    with zipfile.ZipFile(args.ledger) as archive:
        encoded_plan = archive.read("plan.json")
        plan_hash = hashlib.sha256(encoded_plan).hexdigest()
        plan = json.loads(encoded_plan)
        with archive.open("receipts.jsonl") as stream:
            expected = {gid: rows for gid, _, rows in map(json.loads, stream)}
    groups = plan["groups"]
    if args.group is not None and not 0 <= args.group < len(groups):
        parser.error("group is outside the manifest")
    selected = range(len(groups)) if args.all else [args.group]
    with ExitStack() as stack:
        files = {}
        for n, sha in plan["corpus"].items():
            path = args.parents / f"parents-{n}.d6"
            if not file_matches(path, sha):
                raise ValueError(f"Missing or incorrect parent file {path}. Run make_parents.py.")
            files[int(n)] = stack.enter_context(path.open("rb")).fileno()
        db = sqlite3.connect(args.progress_db or ":memory:")
        stack.callback(db.close)
        db.execute("CREATE TABLE IF NOT EXISTS matches (plan TEXT, gid INTEGER, receipt TEXT, PRIMARY KEY(plan,gid))")
        complete = {gid for gid, receipt in db.execute("SELECT gid,receipt FROM matches WHERE plan=?", (plan_hash,))
                    if gid in expected and json.loads(receipt) == expected[gid]}
        def run_group(gid):
            rows = [calculate(task, files, args.counter) for task in groups[gid]]
            if rows != expected[gid]:
                raise ValueError(f"Fresh counter disagrees with saved receipt for group {gid}")
            return gid, rows
        pending = (gid for gid in selected if gid not in complete)
        count = sum(gid in complete for gid in selected)
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            while True:
                batch = list(itertools.islice(pending, 4 * args.workers))
                if not batch:
                    break
                for gid, rows in pool.map(run_group, batch):
                    with db:
                        db.execute("INSERT OR REPLACE INTO matches VALUES (?,?,?)",
                                   (plan_hash, gid, json.dumps(rows)))
                    count += 1
                    if count % 100 == 0:
                        print(f"Matched {count} groups", flush=True)
        if args.all:
            print(f"All {count} groups matched. T(20) = {expected_total}")
        else:
            print(f"Group {args.group}: {len(groups[args.group])} exact task outputs matched.")
if __name__ == "__main__":
    main()
