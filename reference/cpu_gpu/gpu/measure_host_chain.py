import concurrent.futures
import random
from pathlib import Path
import subprocess
import sys
import time

cases = Path("results/host_chain_inputs.txt")
ref = Path("results/host_chain_mac.log")


def run(i):
    return subprocess.check_output(
        ["./host_chain", str(cases), str(i)], text=True
    ).split()


if sys.argv[1] == "reference":
    with ref.open("w") as f:
        for i, _ in enumerate(cases.read_text().splitlines()):
            print(*run(i), file=f, flush=True)
else:
    records = [line.split() for line in ref.read_text().splitlines()]
    count = int(sys.argv[1])
    # Match the mix of large streamed parents and smaller residual chain jobs.
    jobs = [i % len(records) for i in range(count)]
    processes = [
        subprocess.Popen(
            ["./host_chain", str(cases), str(i), "steady"],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            text=True,
        )
        for i in jobs
    ]
    try:
        for p in processes:
            if p.stdout.readline().strip() != "ready":
                raise RuntimeError("worker failed to initialize")
        for p in processes:
            p.stdin.write("4\n")
            p.stdin.flush()
        rates = []
        for j, p in zip(jobs, processes):
            r = p.stdout.readline().split()
            if p.wait() or records[j][3:] != r[3:]:
                raise ValueError("server/Mac checksum differs")
            rates.append(float(records[j][2]) * int(r[1]) / float(r[2]))
        print(count, "chain workers", sum(rates), "effective M4 cores", flush=True)
    finally:
        for p in processes:
            if p.poll() is None:
                p.kill()
                p.wait()
