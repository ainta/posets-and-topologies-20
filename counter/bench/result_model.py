from pathlib import Path
from collections import defaultdict
import csv,json,statistics,math,sys
here=Path(__file__).resolve().parent
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
def summarize(baselines,folder=here):
    prior=22650.66503427936
    fixed=prior-sum(baselines.values())
    routes={r['shape']:r for r in read(folder/'routes.csv')}
    final={s:(h,'previous estimate',0) for s,h in baselines.items() if routes[s]['backend']=='previous'}
    minor=read(folder/'minor.csv')
    for r in minor:final[r['shape']]=(float(r['hours']),'sampled parents and colorings',int(r['sampled_parents']))
    panels={};info={}
    for name in ('refined','confirm'):
        data=defaultdict(list);meta=read(folder/(name+'-meta.csv'))
        for line in (folder/(name+'.log')).read_text().splitlines():
            i,n,draw,bins,t=line.split();r=meta[int(i)];s=r['shape']
            data[s].append(float(t)*int(r['population'])/3600)
            info[s]='complete parents' if int(r['full']) else 'stratified colorings'
        if sum(map(len,data.values()))!=len(meta):raise RuntimeError('incomplete '+name)
        panels[name]=data
    for s,a in panels['refined'].items():
        b=panels['confirm'].get(s,[])
        final[s]=(statistics.mean(a+b),info[s],len(a+b))
    assert set(final)==set(baselines)
    pair=sum(x[0] for x in final.values());total=pair+fixed
    # Same small-profile and inherited estimates in both sensitivity calculations.
    sensitive={}
    for k in (0,1):
        adj=pair
        for s,a in panels['refined'].items():
            b=panels['confirm'].get(s)
            group=(a,b)[k] if b else a[k::2]
            adj+=statistics.mean(group)-final[s][0]
        sensitive[k]=adj+fixed
    report={'prior_total_core_hours':prior,'prior_pair_core_hours':prior-fixed,
            'final_pair_core_hours':pair,'retained_chain_and_width_core_hours':fixed,
            'final_total_core_hours':total,'projected_speedup':prior/total,'fivefold_threshold_core_hours':prior/5,
            'parent_panel_sensitivity_full_core_hours':list(sensitive.values()),
            'server_128_wall_hours_at_80_percent':total/(128*.8),
            'one_192_wall_hours_at_80_percent':total/(192*.8),'six_192_wall_hours_at_80_percent':total/(6*192*.8)}
    if (folder/'mac-calibration.csv').exists():
        eff=statistics.mean(float(r['equivalent_workers']) for r in read(folder/'mac-calibration.csv'))
        report.update(mac_equivalent_pair_workers=eff,mac_wall_days=(pair/eff+fixed/3.235)/24)
    results=folder/'per-profile.csv'
    with results.open('w') as f:
        w=csv.writer(f);w.writerow(['shape','previous_reference_hours','updated_reference_hours','timing_method','sampled_parents'])
        for s in sorted(final):w.writerow([s,baselines[s],*final[s]])
    (folder/'model.json').write_text(json.dumps(report,indent=2)+'\n')
    return report
if __name__=='__main__':
    if (here/'prior.csv').exists():
        base={r['shape']:float(r['hours']) for r in read(here/'prior.csv')}
    else:
        from oldhours import model
        base=model()
        with (here/'prior.csv').open('w') as f:
            w=csv.writer(f);w.writerow(['shape','hours']);w.writerows(sorted(base.items()))
    print(json.dumps(summarize(base),indent=2))
