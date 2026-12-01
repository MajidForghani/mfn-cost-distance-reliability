"""Verification of the illustrative examples in Version 3.
No comparative runtime study is performed. Python standard library only.
The enumerator uses path allocations; the independent oracle searches residual
routes one unit at a time, without using the enumerator's candidate set.
"""
from itertools import product
from functools import lru_cache
from random import Random
from math import prod, inf
from time import perf_counter
from pathlib import Path
import csv
rng=Random(20261126)
def paths(n,E,undirected=False):
    def dfs(v,seen,p):
        if v==n-1: yield p; return
        for i,(u,w) in enumerate(E):
            if u==v and w not in seen: yield from dfs(w,seen|{w},p+(i,))
            if undirected and w==v and u not in seen: yield from dfs(u,seen|{u},p+(i,))
    return list(dfs(0,{0},()))
def algorithm(P,M,L,C,d,lam,B):
    P=[p for p in P if sum(L[i] for i in p)<=lam]; m=len(M); S=set(); q=0
    def rec(j,r,x,b):
        nonlocal q
        if not r: S.add(tuple(x)); q+=1; return
        if j==len(P): return
        p=P[j]; c=sum(C[i] for i in p); k=min(r,*(M[i]-x[i] for i in p))
        for f in range(k+1):
            if f*c>b: break
            rec(j+1,r-f,[v+(f if i in p else 0) for i,v in enumerate(x)],b-f*c)
    rec(0,d,[0]*m,B)
    A={x for x in S if not any(y!=x and all(a<=b for a,b in zip(y,x)) for y in S)}
    return q,S,A
# independent oracle: transmit one unit at a time, discover routes on residual network, no candidate list.
def oracle(n,E,L,C,d,lam,B,undirected=False):
    adj=[[] for _ in range(n)]
    for i,(u,v) in enumerate(E):
        adj[u].append((i,v))
        if undirected:adj[v].append((i,u))
    @lru_cache(None)
    def ok(x,r,b):
        if r==0:return True
        def walk(v,seen,ell,cost,p):
            if v==n-1:
                y=list(x)
                for i in p:y[i]-=1
                return ok(tuple(y),r-1,b-cost)
            for i,w in adj[v]:
                if x[i] and w not in seen and ell+L[i]<=lam and cost+C[i]<=b:
                    if walk(w,seen|{w},ell+L[i],cost+C[i],p+(i,)):return True
            return False
        return walk(0,{0},0,0,())
    return lambda x:ok(x,d,B)

def verify_small(name,n,E,M,L,C,d,lam,B,undirected=False):
    P=paths(n,E,undirected)
    q,S,A=algorithm(P,M,L,C,d,lam,B)
    ok=oracle(n,E,L,C,d,lam,B,undirected)
    state_count=0; minima=set(); successes=0
    for X in product(*(range(v+1) for v in M)):
        feasible=ok(X)
        assert feasible==any(all(a<=b for a,b in zip(Y,X)) for Y in A),(name,X)
        if feasible:
            successes+=1
            if not any(ok(X[:i]+(v-1,)+X[i+1:]) for i,v in enumerate(X) if v):
                minima.add(X)
        state_count+=1
    assert minima==A
    _,_,distance_boundary=algorithm(P,M,L,C,d,lam,d*sum(C))
    assert A=={X for X in distance_boundary if sum(c*x for c,x in zip(C,X))<=B}
    print(name,':',state_count,'states;',q,'allocations;',len(A),'minimal vectors;',successes,'successful states')
    return A

if __name__=='__main__':
    # Fig. 1, original undirected benchmark (shared edge capacities).
    E=[(0,1),(0,2),(0,3),(1,3),(1,4),(2,3),(2,4),(3,4)]
    M=(3,2,2,1,2,1,3,2); L=(1,2,1,3,2,1,2,1); C=(2,3,1,2,1,3,2,1)
    P=paths(5,E,True); assert len(P)==9
    q,S,A=algorithm(P,M,L,C,6,6,6*sum(C))
    assert q==6 and len(S)==6 and sorted(sum(c*x for c,x in zip(C,X)) for X in S)==[20,23,24,24,26,27]
    A=verify_small('Fig. 1',5,E,M,L,C,6,6,24,True)
    assert A=={(2,2,2,0,2,0,2,2),(2,2,2,0,2,1,3,1),(3,1,2,1,2,1,2,2),(3,2,1,1,2,0,2,2)}
    X=(2,2,0,0,1,0,2,0)
    assert oracle(5,E,L,(0,)*8,3,sum(L),0,True)(X)
    assert not oracle(5,E,L,(0,)*8,4,sum(L),0,True)(X)
    Y=X[:1]+(1,)+X[2:]
    assert oracle(5,E,L,(0,)*8,2,sum(L),0,True)(Y)
    assert not oracle(5,E,L,(0,)*8,3,sum(L),0,True)(Y)
    # Fig. 2, original small network.
    E=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]; M=(4,3,4,5,3,4); L=(2,1,3,2,1,2)
    P=paths(4,E,True); assert len(P)==5
    q,_,_=algorithm(P,M,L,(0,)*6,4,sum(L),0); assert q==61
    assert oracle(4,E,L,(0,)*6,11,sum(L),0,True)(M)
    assert not oracle(4,E,L,(0,)*6,12,sum(L),0,True)(M)
    print('Fig. 2: 61 feasible allocations at demand 4; ordinary maximum flow 11')
    # Fig. 3, cyclic directed counterexample.
    E=[(0,1),(0,2),(1,2),(2,1),(1,3),(2,3)]
    assert verify_small('Fig. 3',4,E,(1,)*6,(4,1,1,1,4,1),(1,)*6,2,6,6)=={(1,)*6}
    # The separate constraints can hold although the joint constraint fails.
    E=[(0,1),(0,1)]; M=(1,1); L=(2,10); C=(10,2)
    assert oracle(2,E,L,C,1,5,10)(M) and oracle(2,E,L,C,1,10,5)(M)
    assert verify_small('Parallel-arc example',2,E,M,L,C,1,5,5)==set()
    print('All illustrative checks passed.')
