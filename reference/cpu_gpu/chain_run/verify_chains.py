import sys,random,subprocess,time
sys.path.insert(0,'../speedups')
import three_maxima_reference as r
rnd=random.Random(914);items=[];answers=[]
for m in range(6):
 for p,_ in rnd.sample(r.parents(m),min(8,len(r.parents(m)))):
  ideals=r.ideals_of(p);colors=list(r.all_colorings(ideals,(1<<m)-1))
  for h,b in [(2,2),(3,3),(6,5)]:
   for I,_ in rnd.sample(colors,min(3,len(colors))):
    items.append(' '.join(map(str,(m,h,b,*I,*p))));answers.append(r.chain_kernel(p,ideals,h,b,I))
data='\n'.join(items)+'\n'
for cmd in ['./chain_test','./stream_test']:
 o=subprocess.run([cmd],input=data,text=True,capture_output=True,check=True)
 actual=list(map(int,o.stdout.split()))
 for i,(x,y) in enumerate(zip(actual,answers,strict=True)):
  assert x==y,(cmd,items[i],x,y)
print('Both native chain kernels agreed on',len(answers),'Python reference cases.')
