import json
import os
import subprocess
from pathlib import Path

def encoded(value):
    return json.dumps(value, sort_keys=True, separators=(",",":")).encode()

def validate(task, result):
    term, n, _, count = task
    den = 60**(17-n) if term=="chain" else 1
    if len(result)!=3 or result[0]!=count or result[1]<0 or result[2]!=den:
        raise ValueError(f"invalid result {result} for {task}")

def calculate(task, files, binaries):
    term, n, start, count = task
    unit = 3+(n*n+5)//6
    data = os.pread(files[n],unit*count,unit*start)
    if len(data)!=unit*count or data.count(b"\n")!=count:
        raise ValueError(f"incomplete input {task}")
    if term in ("pair","chain"):
        cmd=[binaries/"chain_run/remaining_rank",term,"17","6",str(n)]
    elif (term,n) in (("width6",11),("width7",10)):
        cmd=[binaries/"speedups/canonical_layer","17",term[-1]]
    else: raise ValueError(f"unexpected job {task}")
    run=subprocess.run(cmd,input=data,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    if run.returncode:
        raise RuntimeError(f"{task}: exit {run.returncode} {run.stderr[-650:]!r}")
    fields={k:int(v) for k,v in (line.split() for line in run.stdout.decode().splitlines())}
    if term in ("pair","chain"):
        result=[fields["parents"],fields["numerator"],fields["denominator"]]
    else:
        result=[fields["parents"],fields["count"],1]
    validate(task,result)
    return result
