from pathlib import Path
from itertools import combinations
import subprocess
base=Path(__file__).resolve().parent
gen=base.parent/'nauty2_9_3/genposetg'
for shape in [(1,1,2,1),(2,1,2,1),(1,2,2,1,1),(2,1,1,2,1),(2,2,2,2),(2,1,2,1,2),(2,2,3,2)]:
    rows=[]
    for j,s in combinations(range(len(shape)),2):
        m=sum(shape)-shape[j]-shape[s]
        data=subprocess.check_output([gen,str(m),'t','q'],stderr=subprocess.DEVNULL)
        answer=subprocess.check_output([base/'check',str(j),str(s),*map(str,shape)],input=data).decode().split()
        assert int(answer[0]);rows.append(int(answer[1]))
    assert len(set(rows))==1,(shape,rows)
    print(shape,len(rows),rows[0],flush=True)
