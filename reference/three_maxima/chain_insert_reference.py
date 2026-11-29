"""Exact reference for posets with longest-chain rank layers of size <= b.
Uses rank-ordered weighted parent generation, then a chain-insertion DP.
Intended for verification at small n, not an optimized production implementation.
"""
from collections import defaultdict, Counter
from functools import lru_cache
from itertools import combinations_with_replacement
from math import factorial, comb, lcm, prod
import sys

@lru_cache(None)
def parents(m):
    """Yield strict predecessor masks, weighted by number of labeled parents."""
    out = []
    def dfs(pred, last, weight):
        t = len(pred)
        if t == m:
            out.append((pred, weight)); return
        ideals = [0]
        for i, p in enumerate(pred):
            ideals += [x | (1 << i) for x in ideals if not p & ~x]
        opts = [x for x in ideals if x & last] if t else [0]
        for s in range(1, m-t+1):
            for ds in combinations_with_replacement(opts, s):
                w = comb(m-t,s)*factorial(s)//prod(factorial(v) for v in Counter(ds).values())
                dfs(pred+ds, ((1<<s)-1)<<t, weight*w)
    dfs((),0,1)
    return out

def per_parent(pred,h,b):
    m=len(pred); full=(1<<m)-1; den=lcm(*range(1,b+1))
    ideals=[0]
    for i,p in enumerate(pred):
        ideals += [x|(1<<i) for x in ideals if not p&~x]
    pairs=[]
    for J in ideals:
        B=J
        for i,p in enumerate(pred):
            if not J>>i&1: B &= p
        pairs.extend((D,J) for D in ideals if not D&~B)
    # (D,J,E,R): current chain point's lower ideal, complement of upper filter,
    # Q vertices assigned ranks <= current rank, and exactly current rank.
    states={(0,0,0,0):1}
    for i in range(1,h+1):
        nxt=defaultdict(int)
        for (D0,J0,E,R0),v in states.items():
            available=sum(1<<j for j,p in enumerate(pred) if not E>>j&1 and not p&~E)
            for D,J in pairs:
                if D0&~D or J0&~J or D&~E: continue
                R=available&J
                if R.bit_count()>=b: continue
                F=E|R
                if (full^F).bit_count()>(h-i)*(b-1): continue
                if i==h and F!=full: continue
                factor=den//(1+(D&R0).bit_count()) if i>1 else 1
                nxt[D,J,F,R]+=v*factor
        states=nxt
    return sum(v*(den//(1+R.bit_count())) for (D,J,E,R),v in states.items())

def narrow(n,b):
    den=lcm(*range(1,b+1)); result=0
    for h in range((n+b-1)//b,n+1):
        m=n-h
        num=sum(weight*per_parent(pred,h,b) for pred,weight in parents(m))
        num*=factorial(n)//factorial(m)
        q,r=divmod(num,den**h); assert r==0
        result+=q
    return result

if __name__=='__main__':
    if len(sys.argv)==3:
        print(narrow(int(sys.argv[1]),int(sys.argv[2])))
    else:
        import subprocess
        from time import perf_counter
        from pathlib import Path
        binary=str(Path(__file__).with_name('rank_layer_count'))
        for b,maxn in [(1,8),(2,8),(3,7)]:
            for n in range(1,maxn+1):
                if b>n: continue
                t=perf_counter(); count=narrow(n,b)
                expected=int(subprocess.check_output([binary,str(n),'1',str(b)],stderr=subprocess.DEVNULL).decode().splitlines()[-1].split(',')[1]);assert count==expected,(n,b,count,expected)
                print(f'n={n} b={b} count={count} seconds={perf_counter()-t:.3f}',flush=True)
