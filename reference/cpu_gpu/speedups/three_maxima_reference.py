"""Exact reference algorithm for F(n): labeled posets with a nonempty subset
of {1,2,3} assigned to each vertex, antitone along the order.
M_3(n+3) = binom(n+3,3)*F(n).

Decomposition: remove a rank layer of size >=t; otherwise remove a longest
chain of length >=t; otherwise remove the earliest largest adjacent pair of
rank layers. For n=17,t=6 all parents have at most 11 vertices.
This is a reference (Python), not a production-scale implementation.
"""
from itertools import combinations_with_replacement
from functools import lru_cache
from math import factorial, comb, lcm, prod
from collections import defaultdict, Counter
from chain_insert_reference import parents

KNOWN = [1,7,87,1783,57459,2816707,204959247,21724257583,3304165604379,712378031600107,215515849098389367,90707244523966924663,52724372631527048291619,42056409721587799274618707,45782785722779969368328558367,67688268060351707364945035201023]

def submasks(s):
    x=s
    while True:
        yield x
        if not x:return
        x=(x-1)&s

def ideals_of(pred):
    ideals=[0]
    for i,p in enumerate(pred):ideals += [x|(1<<i) for x in ideals if not p&~x]
    return ideals

def rank_layers(pred):
    r=[];layers=[]
    for i,p in enumerate(pred):
        a=1+max((r[j] for j in range(i) if p>>j&1),default=0)
        r.append(a)
        if a>len(layers):layers.append(0)
        layers[a-1]|=1<<i
    return layers

def all_colorings(ideals,full):
    # Quotient out the six global permutations of the three new maxima.
    for i,a in enumerate(ideals):
        for j in range(i,len(ideals)):
            b=ideals[j];need=full^(a|b)
            for k in range(j,len(ideals)):
                c=ideals[k]
                if need&~c:continue
                yield (a,b,c), (1 if i==k else 3 if i==j or j==k else 6)

def allowed_colors(D,U,I):
    lo=sum(1<<k for k,x in enumerate(I) if U&x)
    hi=sum(1<<k for k,x in enumerate(I) if not D&~x)
    if lo&~hi:return ()
    return tuple(lo|s for s in submasks(hi^lo) if lo|s)

def placements(pred,ideals,lower,prev):
    full=(1<<len(pred))-1
    # placements of a new vertex in the gap; prev=0 allows no lower predecessor.
    out=[]
    for J in ideals:
        if lower&~J:continue
        U=full^J;B=lower
        for i,p in enumerate(pred):
            if U>>i&1:B&=p
        for D in ideals:
            if D&~B or (prev and not D&prev):continue
            out.append((D,U))
    return out

def cover_sum(f,required,w):
    # dictionary indexed by subsets of required, values for exact intersections
    ans=0
    for T in submasks(required):
        c=sum(f.get(X,0) for X in submasks(T))
        ans+=(-1 if (required^T).bit_count()%2 else 1)*c**w
    return ans

def single(pred,w):
    layers=rank_layers(pred);full=(1<<len(pred))-1;ideals=ideals_of(pred)
    ans=0;lower=0
    for j in range(len(layers)+1):
        if all(x.bit_count()<=w-(i<j) for i,x in enumerate(layers)):
            prev=layers[j-1] if j else 0
            nex=layers[j] if j<len(layers) else 0
            P=placements(pred,ideals,lower,prev)
            for I,mult in all_colorings(ideals,full):
                f=defaultdict(int)
                for D,U in P:f[U&nex]+=len(allowed_colors(D,U,I))
                ans+=mult*cover_sum(f,nex,w)
        if j<len(layers):lower|=layers[j]
    return ans

def pair_kernel(pred,ideals,lower,prev,nex,a,b,I):
    # Type bitmask is D union (upper\U) union complement of the nonempty color.
    # A-to-B edge is permitted iff A's type mask is a subset of B's.
    m=len(pred);full=(1<<m)-1;upper=full^lower;allbits=(1<<(m+3))-1
    def types(require):
        return [D|(upper^U)|((7^S)<<m) for D,U in placements(pred,ideals,lower,require) for S in allowed_colors(D,U,I)]
    A=types(prev);B=types(0)
    # Enumerate the B types as a multiset. Every successor rank vertex needs
    # a predecessor in B. Inclusion-exclusion forces each B vertex to have
    # an A predecessor. Each A then chooses its type and incident edges.
    ans=0
    for bs in combinations_with_replacement(B,b):
        z=nex
        for x in bs:z&=x
        if z:continue
        f=[0]*(1<<b);f[0]=len(A);inter=[allbits]*(1<<b)
        for S in range(1,1<<b):
            i=(S&-S).bit_length()-1
            inter[S]=inter[S^(1<<i)]&bs[i]
            f[S]=sum(not x&~inter[S] for x in A)
        for i in range(b):
            for S in range(1<<b):
                if S>>i&1:f[S]+=f[S^(1<<i)]
        v=sum((-1 if (b-S.bit_count())%2 else 1)*x**a for S,x in enumerate(f))
        ans+=v*factorial(b)//prod(factorial(x) for x in Counter(bs).values())
    return ans

def pair_count(n,t):
    ans=0
    for a in range(1,t):
        for b in range(1,t):
            if a+b<t or a+b>n:continue
            m=n-a-b
            for pred,weight in parents(m):
                layers=rank_layers(pred);sizes=[x.bit_count() for x in layers]
                if len(sizes)+2>=t or any(x>=t for x in sizes):continue
                ideals=ideals_of(pred);full=(1<<m)-1;lower=0
                for j in range(len(layers)+1):
                    ss=sizes[:j]+[a,b]+sizes[j:]
                    adj=[x+y for x,y in zip(ss,ss[1:])]
                    if adj.index(max(adj))==j:
                        prev=layers[j-1] if j else 0
                        nex=layers[j] if j<len(layers) else 0
                        z=sum(mult*pair_kernel(pred,ideals,lower,prev,nex,a,b,I) for I,mult in all_colorings(ideals,full))
                        ans+=weight*comb(n,a)*comb(n-a,b)*z
                    if j<len(layers):lower|=layers[j]
    return ans

def chain_kernel(pred,ideals,h,b,I):
    m=len(pred);full=(1<<m)-1;den=lcm(*range(1,b+1))
    pairs=[]
    for J in ideals:
        U=full^J;B=J
        for i,p in enumerate(pred):
            if U>>i&1:B&=p
        for D in ideals:
            if D&~B:continue
            for S in allowed_colors(D,U,I):pairs.append((D,J,S))
    states={(0,0,0,0,7):1}
    for i in range(1,h+1):
        nxt=defaultdict(int)
        for (D0,J0,E,R0,S0),v in states.items():
            available=sum(1<<j for j,p in enumerate(pred) if not E>>j&1 and not p&~E)
            for D,J,S in pairs:
                if D0&~D or J0&~J or D&~E or S&~S0:continue
                R=available&J
                if R.bit_count()>=b:continue
                F=E|R
                if (full^F).bit_count()>(h-i)*(b-1):continue
                factor=den//(1+(D&R0).bit_count()) if i>1 else 1
                nxt[D,J,F,R,S]+=v*factor
        states=nxt
    return sum(v*(den//(1+R.bit_count())) for (D,J,E,R,S),v in states.items() if E==full)

def chain_count(n,t):
    b=t-1;den=lcm(*range(1,b+1));ans=0
    for h in range(max(t,(n+b-1)//b),n+1):
        m=n-h;num=0
        for pred,weight in parents(m):
            ideals=ideals_of(pred);full=(1<<m)-1
            num+=weight*sum(mult*chain_kernel(pred,ideals,h,b,I) for I,mult in all_colorings(ideals,full))
        num*=factorial(n)//factorial(m)
        q,r=divmod(num,den**h);assert r==0;ans+=q
    return ans

def count(n,t):
    assert n>(t-1)*((t-1+1)//2), 'threshold does not ensure coverage'
    L=0
    for w in range(t,n+1):
        L+=comb(n,w)*sum(weight*single(pred,w) for pred,weight in parents(n-w))
    C=chain_count(n,t)
    D=pair_count(n,t)
    return L,C,D

if __name__=='__main__':
    from time import perf_counter
    import sys
    if len(sys.argv)==3:
        n,t=map(int,sys.argv[1:]);z=count(n,t);print(z,sum(z))
    else:
        for n,t in [(3,3),(4,3),(5,3),(6,3),(7,4),(8,4)]:
            start=perf_counter();z=count(n,t);s=sum(z)
            assert s==KNOWN[n],(n,t,z,s,KNOWN[n])
            print(n,t,z,s,round(perf_counter()-start,3),flush=True)
