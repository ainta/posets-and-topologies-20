"""Aggregate a fresh minor timing replay using its exact stratum populations."""
import csv,statistics,sys
from collections import defaultdict
from pathlib import Path
root=Path(__file__).resolve().parent
meta=list(csv.DictReader((root/'minor-meta.csv').open()))
reference={r['shape']:r for r in csv.DictReader((root/'minor.csv').open())}
groups=defaultdict(list)
for line in Path(sys.argv[1]).read_text().splitlines():
    i,n,sec,setup=line.split();groups[meta[int(i)]['shape']].append(float(sec))
if sum(map(len,groups.values()))!=len(meta):raise SystemExit('input is incomplete')
out=csv.DictWriter(sys.stdout,fieldnames=['shape','key','population','sampled_parents','hours','se_hours'])
out.writeheader()
for s,values in groups.items():
    r=reference[s];n=len(values);population=int(r['population'])
    out.writerow(dict(shape=s,key=r['key'],population=population,sampled_parents=n,
                      hours=statistics.mean(values)*population/3600,
                      se_hours=(statistics.stdev(values)*population/(n**.5*3600)) if n>1 else 0))
