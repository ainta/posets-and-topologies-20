from pathlib import Path
import csv,subprocess,time,sys
here=Path(__file__).resolve().parent
root=here.parent
reference={r['shape']:r for r in csv.DictReader((here/'complete-targets.csv').open())}
routes={r['shape']:r for r in csv.DictReader((here/'routes.csv').open())}
# These five complete checks cover the original maximum adjacent removal rule.
for name in sys.argv[1:] or reference:
    shape=list(map(int,name.split('-')))
    j=max(range(len(shape)-1),key=lambda i:shape[i]+shape[i+1])
    policy=routes[name]
    result=[]
    for kernel,lo,hi in [('previous',j,j+1),('split',int(policy['lower_gap']),int(policy['upper_gap'])+1)]:
        m=sum(shape)-shape[lo]-shape[hi]
        data=subprocess.check_output([root/'nauty2_9_3/genposetg',str(m),'t','q'],stderr=subprocess.DEVNULL)
        start=time.perf_counter()
        answer=subprocess.check_output([root/'chain_run/exact_profile',kernel,str(lo),str(hi),*map(str,shape)],input=data).decode().split()
        seconds=time.perf_counter()-start
        assert answer[1]==reference[name]['exact_total'],(name,kernel,answer)
        result.append(seconds)
    print(name,*result,result[0]/result[1],flush=True)
