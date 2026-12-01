"""Version 5 reference solver (exact, nonnegative integer/rational input).
Not an optimized performance implementation. Path/arc indices are zero-based.
Undirected edges have a single shared capacity. If paths are supplied they must
be the complete list of simple source-sink paths (or a known safe reduction).
"""
from bisect import bisect_left
from heapq import heappush, heappop
from math import inf
from dataclasses import dataclass
from cat_generator import cat


def adjacency(n, E, M, undirected=False):
    adj=[[] for _ in range(n)]
    for i,(v,w) in enumerate(E):
        if M[i] <= 0: continue
        adj[v].append((w,i))
        if undirected: adj[w].append((v,i))
    return adj


def destination_bounds(n, E, M, weights, undirected=False):
    rev=adjacency(n, [(w,v) for v,w in E], M, undirected)
    D=[inf]*n; D[-1]=0; heap=[(0,n-1)]
    while heap:
        dv,v=heappop(heap)
        if dv!=D[v]: continue
        for w,i in rev[v]:
            z=dv+weights[i]
            if z<D[w]: D[w]=z; heappush(heap,(z,w))
    return D


def eligible_paths(n,E,M,L,C,d,lam,B,undirected=False):
    """Enumerate simple paths using both safe destination bounds, for d>0."""
    assert d>0
    DL=destination_bounds(n,E,M,L,undirected)
    DC=destination_bounds(n,E,M,C,undirected)
    if DC[0]==inf or DL[0]>lam or d*DC[0]>B: return
    adj=adjacency(n,E,M,undirected); reserve=(d-1)*DC[0]
    def dfs(v,seen,P,length,cost):
        if length+DL[v]>lam or cost+DC[v]+reserve>B: return
        if v==n-1:
            yield P; return
        for w,i in adj[v]:
            if w not in seen:
                yield from dfs(w,seen|{w},P+(i,),length+L[i],cost+C[i])
    yield from dfs(0,{0},(),0,0)


@dataclass
class Reduced:
    P:list
    U:list
    C:list
    S:list
    W:list
    negS:list
    lo_cost:object
    hi_cost:object
    lower:list

    def mincost(self,j,r):
        """Minimum cost over bounded-sum suffix j..k-1; infinity if infeasible."""
        if r==0: return 0
        if r<0 or r>self.S[j]: return inf
        # -S is strictly increasing after removing zero bounds.
        b=bisect_left(self.negS,-r,j,len(self.S))-1
        if self.S[b+1]==r: b+=1
        assert j<=b<len(self.U) and self.S[b+1]<r<=self.S[b]
        return self.W[b+1]+(r-self.S[b+1])*self.C[b]


def preprocess(P,M,L,C,d,lam,B):
    """Return safe reduced, cost-ordered path system, or None if certified empty."""
    assert d>0
    entries=[]
    for path in P:
        u=min(d,*(M[i] for i in path))
        if u>0 and sum(L[i] for i in path)<=lam:
            entries.append((tuple(path),u,sum(C[i] for i in path)))
    if not entries: return None
    cmin=min(c for p,u,c in entries)
    if B<d*cmin: return None
    reduced=[]
    for path,u,c in entries:
        if c>cmin: u=min(u,(B-d*cmin)//(c-cmin))
        if u: reduced.append((path,u,c))
    reduced.sort(key=lambda e:-e[2])  # stable ties
    P=[x[0] for x in reduced]; U=[x[1] for x in reduced]; cp=[x[2] for x in reduced]
    k=len(U); S=[0]*(k+1); W=[0]*(k+1)
    for j in range(k-1,-1,-1):
        S[j]=S[j+1]+U[j]; W[j]=W[j+1]+U[j]*cp[j]
    if d>S[0]: return None
    R=Reduced(P,U,cp,S,W,[-s for s in S],0,0,[0]*len(M))
    R.lo_cost=R.mincost(0,d)
    if R.lo_cost>B: return None
    r=d
    for u,c in zip(U,cp):
        f=min(r,u); R.hi_cost+=f*c; r-=f
        if not r: break
    for p,u in zip(P,U):
        for i in p: R.lower[i]+=u
    R.lower=[max(0,d-S[0]+a) for a in R.lower]
    if any(a>b for a,b in zip(R.lower,M)) or sum(c*x for c,x in zip(C,R.lower))>B: return None
    return R


def acyclic(n,E,X):
    adj=[[] for _ in range(n)]; indeg=[0]*n
    for (v,w),x in zip(E,X):
        if x>0: adj[v].append(w); indeg[w]+=1
    todo=[v for v in range(n) if indeg[v]==0]; visited=0
    while todo:
        v=todo.pop(); visited+=1
        for w in adj[v]:
            indeg[w]-=1
            if indeg[w]==0: todo.append(w)
    return visited==n


def selective_minima(n,E,M,candidates,undirected=False):
    """All distinct minimal vectors. Acyclic acceptance only for directed graphs."""
    if not undirected and acyclic(n,E,M): return set(candidates)
    accepted=[]
    for X in sorted(candidates,key=sum):
        weight=sum(X)
        if not undirected and acyclic(n,E,X):
            accepted.append((weight,X)); continue
        dominated=False
        for w,Y in accepted:
            if w>=weight: break
            if all(y<=x for y,x in zip(Y,X)):
                dominated=True; break
        if not dominated: accepted.append((weight,X))
    return {X for w,X in accepted}


def solve(n,E,M,L,C,d,lam,B,undirected=False,*,method='cat',P=None):
    """Return (feasible allocation count, distinct candidates, minimal boundary)."""
    if method not in ('cat','recursive'): raise ValueError(method)
    if d==0:
        z={(0,)*len(M)}; return 1,z,z.copy()
    if P is None: P=eligible_paths(n,E,M,L,C,d,lam,B,undirected)
    R=preprocess(P,M,L,C,d,lam,B)
    if R is None: return 0,set(),set()
    candidates=set(); q=0; X=[0]*len(M)
    if method=='cat':
        v=0; K=0; budget_active=R.hi_cost>B
        def change(j,delta):
            nonlocal v,K
            for i in R.P[j]:
                old=X[i]; new=old+delta
                v+=int(new>M[i])-int(old>M[i]); X[i]=new
            if budget_active: K+=R.C[j]*delta
        for F in cat(R.U,d,change):
            if v==0 and (not budget_active or K<=B):
                q+=1; candidates.add(tuple(X))
    else:
        residual=list(M); k=len(R.U)
        def rec(j,r,b):
            nonlocal q
            if r==0:
                q+=1; candidates.add(tuple(m-z for m,z in zip(M,residual))); return
            if r>R.S[j] or R.mincost(j,r)>b: return
            p=R.P[j]; c=R.C[j]
            lo=max(0,r-R.S[j+1]); hi=min(R.U[j],r,*(residual[i] for i in p))
            if c>0: hi=min(hi,b//c)
            for f in range(lo,hi+1):
                for i in p: residual[i]-=f
                rec(j+1,r-f,b-c*f)
                for i in p: residual[i]+=f
        rec(0,d,B)
    return q,candidates,selective_minima(n,E,M,candidates,undirected)
