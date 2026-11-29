from fractions import Fraction
from subprocess import run,PIPE
from pathlib import Path
import sys
sys.path.insert(0,'../speedups')
import three_maxima_reference as ref
def calc(mode,n,t,m):
 d=run(['../nauty2_9_3/genposetg',str(m),'t','q'],capture_output=True,check=True).stdout if m else b''
 out=run(['./remaining',mode,str(n),str(t),str(m)],input=d,capture_output=True,check=True)
 v=dict(s.split() for s in out.stdout.decode().splitlines());return Fraction(int(v['numerator']),int(v['denominator']))
for n,t in [(3,3),(4,3),(5,3),(6,3),(7,4),(8,4)]:
 for mode,expected in [('chain',ref.chain_count(n,t)),('pair',ref.pair_count(n,t))]:
  found=sum(calc(mode,n,t,m) for m in range(n-t+1));assert found==expected,(mode,n,found,expected)
print('Canonical native chain and pair totals each match the original through n=8.')
