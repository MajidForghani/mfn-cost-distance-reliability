"""Boundary enumeration implementations for joint distance/budget study.
Original algorithms are reconstructed from published descriptions; no baseline
uses the proposed CAT generator. Full arc coordinates are preserved.
"""
from collections import deque
from dataclasses import dataclass, field
from time import perf_counter
from math import inf
from itertools import product
from bisect import bisect_left
from heapq import heappop, heappush
from cat_generator import cat
from reduced_solver import eligible_paths, preprocess, acyclic, adjacency, destination_bounds
from generators import fb, knuth_q, implicit_budget

@dataclass
class Instance:
    id: str
    n: int
    E: list
    M: list
    L: list
    C: list
    d: int
    lam: int
    B: int
    undirected: bool=False
    suite: str='joint_dag'
    family: str='custom'
    meta: dict=field(default_factory=dict)
    def __post_init__(self):
        self.E=[tuple(a) for a in self.E]
        self.M=list(self.M);self.L=list(self.L);self.C=list(self.C)
        assert self.n>=2 and len(self.E)==len(self.M)==len(self.L)==len(self.C)
        assert all(0<=u<self.n and 0<=v<self.n and u!=v for u,v in self.E)
        assert all(type(x)==int and x>=0 for x in self.M+self.L+self.C+[self.d,self.lam,self.B])
    @property
    def dag(self):return not self.undirected and acyclic(self.n,self.E,self.M)
    @property
    def m(self):return len(self.E)
    @property
    def nonbinding_budget(self):return self.B>=self.d*sum(self.C)
    @property
    def nonbinding_distance(self):return self.lam>=sum(self.L)


def metrics():
    return dict(paths_generated=0,eligible_paths=0,retained_paths=0,redundant_arcs=0,
                visited_allocations=0,group_d_vectors=0,group_visits=0,group_combinations=0,
                search_nodes=0,pruned_nodes=0,coordinate_changes=0,arc_updates=0,
                feasible_allocations=0,feasible_scope='joint',distinct_candidates=0,
                cyclic_candidates_tested=0,dominance_comparisons=0,
                path_seconds=0.,prep_seconds=0.,enumeration_seconds=0.,minimality_seconds=0.)


def all_paths(n,E,M,undirected=False):
    """Shared ordinary simple-path enumerator. Adjacency and arc IDs deterministic.
    Explicit stack, no length/cost pruning. Parallel arcs retain distinct IDs.
    """
    adj=adjacency(n,E,M,undirected); stack=[(0,iter(adj[0]))]; seen={0}; path=[]
    while stack:
        v,it=stack[-1]
        try:w,i=next(it)
        except StopIteration:
            stack.pop();seen.remove(v)
            if path:path.pop()
            continue
        if w in seen:continue
        if w==n-1:yield tuple(path+[i]);continue
        path.append(i);seen.add(w);stack.append((w,iter(adj[w])))


def path_entries(P,I):
    out=[]
    for p in P:
        if sum(I.L[i] for i in p)>I.lam:continue
        u=min(I.d,*(I.M[i] for i in p))
        if u:out.append((p,u,sum(I.C[i] for i in p)))
    return out


def maxflow(n,E,M,*,limit=None,undirected=False):
    """Exact Edmonds-Karp; aggregation supports parallel arcs.
    If limit is given, returns min(maxflow, limit), enough for deletion bounds.
    Bidirectional residual model for ordinary undirected max flow is valid by cancellation.
    """
    if limit==0:return 0
    adj=[{} for _ in range(n)]
    for (u,v),c in zip(E,M):
        if c<=0:continue
        adj[u][v]=adj[u].get(v,0)+c;adj[v].setdefault(u,0)
        if undirected:adj[v][u]+=c
    value=0;t=n-1
    while limit is None or value<limit:
        pred=[-1]*n;pred[0]=0;Q=deque([0])
        while Q and pred[t]<0:
            u=Q.popleft()
            for v,c in adj[u].items():
                if c>0 and pred[v]<0:
                    pred[v]=u;Q.append(v)
                    if v==t:break
        if pred[t]<0:break
        v=t;f=inf if limit is None else limit-value
        while v:
            u=pred[v];f=min(f,adj[u][v]);v=u
        v=t
        while v:
            u=pred[v];adj[u][v]-=f;adj[v][u]+=f;v=u
        value+=f
    return value


def deletion_lower(I):
    M=I.M.copy(); lower=[]
    for i,c in enumerate(I.M):
        if not c:lower.append(0);continue
        M[i]=0; lower.append(max(0,I.d-maxflow(I.n,I.E,M,limit=I.d,undirected=I.undirected)));M[i]=c
    return lower


def shortest_from_source(n,E,M,L):
    # destination_bounds expects t=n-1; use a direct Dijkstra from vertex 0.
    a=adjacency(n,E,M);D=[inf]*n;D[0]=0;heap=[(0,0)]
    while heap:
        x,v=heappop(heap)
        if x!=D[v]:continue
        for w,i in a[v]:
            z=x+L[i]
            if z<D[w]:D[w]=z;heappush(heap,(z,w))
    return D


def distance_redundancy(I):
    """Xu24 Theorem 1. On a DAG the two shortest subpaths cannot use arc a.
    Thus two graph-wide Dijkstra searches exactly replace per-arc deletions.
    Returns mask in original arc coordinates (zeros for removed arcs).
    """
    assert I.dag
    S=shortest_from_source(I.n,I.E,I.M,I.L)
    T=destination_bounds(I.n,I.E,I.M,I.L)
    return [c if S[u]+l+T[v]<=I.lam else 0 for (u,v),c,l in zip(I.E,I.M,I.L)]


def minima(I,Q,stats,selective):
    """DAG shortcut common to all algorithms. General tests never reject by cycle alone."""
    if I.dag:return Q
    if not selective:
        out=set()
        ordered=sorted(Q)
        for X in ordered:
            dominated=False
            for Y in ordered:
                if X==Y:continue
                stats['dominance_comparisons']+=1
                if all(y<=x for x,y in zip(X,Y)):
                    dominated=True;break
            if not dominated:out.add(X)
        return out
    accepted=[]
    for X in sorted(Q,key=lambda x:(sum(x),x)):
        w=sum(X)
        if not I.undirected and acyclic(I.n,I.E,X):accepted.append((w,X));continue
        if not I.undirected:stats['cyclic_candidates_tested']+=1
        dominated=False
        for v,Y in accepted:
            if v>=w:break
            stats['dominance_comparisons']+=1
            if all(y<=x for x,y in zip(X,Y)):dominated=True;break
        if not dominated:accepted.append((w,X))
    return {X for _,X in accepted}


def result_zero(I,st):
    st['visited_allocations']=st['feasible_allocations']=st['distinct_candidates']=1
    return {(0,)*I.m},st


def grouped(I,mode,*,solver='fb',cache_limit=20000):
    """Xu24 §3.3, Xu21 §4.1 and their stated DAG adaptations.
    Each source group is enumerated with an independent non-CAT bounded generator.
    Distance/COST constraints are applied at the published stages, except in CI.
    Group loads are accumulated once; Cartesian product streamed, small groups cached.
    """
    assert I.dag, 'Literature comparisons are restricted to directed DAGs'
    if mode=='xu24':assert I.nonbinding_budget
    if mode=='xu21':assert I.nonbinding_distance
    st=metrics()
    if I.d==0:return result_zero(I,st)
    is21=mode.startswith('xu21');ci=mode in ('xu24-ci','xu24-ci-q');cf=mode=='xu24-cf'
    if cf or mode=='xu24':st['feasible_scope']='distance'
    use_cost=is21 or ci
    gen=knuth_q if is21 or solver=='q' else fb
    t=perf_counter()
    mask=I.M if is21 else distance_redundancy(I)
    st['redundant_arcs']=sum(c>0 and z==0 for c,z in zip(I.M,mask))
    P=list(all_paths(I.n,I.E,mask));st['paths_generated']=len(P)
    st['path_seconds']=perf_counter()-t;t=perf_counter()
    entries=path_entries(P,I);st['eligible_paths']=st['retained_paths']=len(entries)
    # Xu21: compute original arc deletion bounds, not our new path-incidence bounds.
    lower=deletion_lower(I) if is21 else [0]*I.m
    # Include all surviving source arcs, including groups with no admissible MP.
    outs=[i for i,(u,v) in enumerate(I.E) if u==0 and mask[i]>0]
    by={i:[] for i in outs}
    for p,u,c in entries:by[p[0]].append((p,u,c))
    groups=[by[i] for i in outs];g=len(outs)
    group_bounds=[[u for _,u,_ in G] for G in groups];group_sums=[sum(U) for U in group_bounds]
    low=[lower[i] for i in outs];up=[min(I.d,I.M[i]) for i in outs]
    st['prep_seconds']=perf_counter()-t
    if any(l>u for l,u in zip(low,up)) or I.d<sum(low) or I.d>sum(up) or not groups:
        return set(),st
    t=perf_counter();Q=set();X=[0]*I.m
    # Cache only a bounded number of small, independently solved group lists.
    # A large group is regenerated on demand; never truncated or silently dropped.
    cache={};used=0
    def raw_group(j,r):
        paths=groups[j];U=group_bounds[j]
        for f in gen(U,r):
            st['group_visits']+=1
            Z={};cost=0
            for (p,u,c),x in zip(paths,f):
                if x:
                    if use_cost:cost+=c*x
                    for i in p:Z[i]=Z.get(i,0)+x;st['arc_updates']+=1
            # For unintegrated modes, even group-local conflicts are tested at full join.
            if ci and (cost>I.B or any(x>I.M[i] for i,x in Z.items())):
                st['pruned_nodes']+=1;continue
            yield tuple(sorted(Z.items())),cost
    def options(j,r):
        nonlocal used
        key=(j,r)
        if key in cache:yield from cache[key];return
        if used>=cache_limit:
            yield from raw_group(j,r);return
        # Stream first pass while saving only up to a fixed cache budget.
        pending=[];save=True
        for item in raw_group(j,r):
            if save:
                if used+len(pending)<cache_limit:pending.append(item)
                else:pending=[];save=False
            yield item
        if save and used+len(pending)<=cache_limit:
            cache[key]=pending;used+=len(pending)
    # Source demand bounds in Xu21 are translated to a zero-based equation.
    for fv in gen([u-l for u,l in zip(up,low)],I.d-sum(low)):
        D=tuple(v+l for v,l in zip(fv,low));st['group_d_vectors']+=1
        # Feasibility guard for empty/path-capacity-deficient subgroups.
        if any(r>s for r,s in zip(D,group_sums)):
            st['pruned_nodes']+=1;continue
        local=set()
        # g is number of source arcs, small in experimental corpus.
        def join(j,cost):
            st['search_nodes']+=1
            if j==g:
                st['visited_allocations']+=1;st['group_combinations']+=1
                if (is21 or ci) and cost>I.B:return
                if any(x>m or x<l for x,m,l in zip(X,I.M,lower)):return
                st['feasible_allocations']+=1
                local.add(tuple(X));return
            for z,c in options(j,D[j]):
                if ci and (cost+c>I.B or any(X[i]+x>I.M[i] for i,x in z)):
                    st['pruned_nodes']+=1;continue
                for i,x in z:X[i]+=x;st['arc_updates']+=1
                join(j+1,cost+c)
                for i,x in z:X[i]-=x;st['arc_updates']+=1
        join(0,0)
        # Xu21 uses within-D duplicate removal. Exact tuple hash avoids rounding
        # collisions of its proposed transcendental encoding. On a DAG all
        # candidates pass cycle checking, so no repeated cycle checks are needed.
        Q.update(local)
    st['enumeration_seconds']=perf_counter()-t;t=perf_counter()
    st['distinct_candidates']=len(Q)
    if cf:Q={X for X in Q if sum(c*x for c,x in zip(I.C,X))<=I.B}
    st['minimality_seconds']=perf_counter()-t
    return Q,st


@dataclass
class Raw:
    P:list;U:list;C:list;S:list;hi_cost:int


def raw_system(P,I):
    e=path_entries(P,I);e.sort(key=lambda x:-x[2])
    P=[x[0] for x in e];U=[x[1] for x in e];C=[x[2] for x in e]
    S=[0]*(len(U)+1)
    for j in range(len(U)-1,-1,-1):S[j]=S[j+1]+U[j]
    if not U or I.d>S[0]:return None
    return Raw(P,U,C,S,I.d*max(C))


def recursive_alloc(I,R,st,cost_bound):
    """Iterative implementation of the V5 residual recursion.
    Maintains one residual array; stack restores applied flows on backtracking.
    The only toggle is indexed relaxed remaining-cost query.
    """
    Q=set();res=I.M.copy();k=len(R.U)
    def make(j,r,b):
        st['search_nodes']+=1
        if r==0:
            st['visited_allocations']+=1;st['feasible_allocations']+=1
            Q.add(tuple(m-x for m,x in zip(I.M,res)));return None
        if j>=k or r>R.S[j] or (cost_bound and R.mincost(j,r)>b):
            st['pruned_nodes']+=1;return None
        p=R.P[j];c=R.C[j]
        lo=max(0,r-R.S[j+1]);hi=min(R.U[j],r,*(res[i] for i in p))
        if c:hi=min(hi,b//c)
        if lo>hi:st['pruned_nodes']+=1;return None
        # last field = last value applied at this level, undone at next iteration.
        return [j,r,b,iter(range(lo,hi+1)),0]
    root=make(0,I.d,I.B);stack=[root] if root is not None else []
    while stack:
        frame=stack[-1];j,r,b,it,old=frame;p=R.P[j];c=R.C[j]
        if old:
            for i in p:res[i]+=old;st['arc_updates']+=1
            frame[4]=0
        try:f=next(it)
        except StopIteration:stack.pop();continue
        if f:
            for i in p:res[i]-=f;st['arc_updates']+=1
            frame[4]=f
        child=make(j+1,r-f,b-c*f)
        if child is not None:stack.append(child)
    return Q


def proposed(I,*,generator='cat',incremental=True,reductions=True,direct=True,selective=True,recursive=False,cost_bound=True):
    """Factorized implementation of V5 and matched ablations.
    CAT reference generator and exact V5 preprocess are imported unchanged.
    """
    st=metrics()
    if I.d==0:return result_zero(I,st)
    t=perf_counter()
    P=list(eligible_paths(I.n,I.E,I.M,I.L,I.C,I.d,I.lam,I.B,I.undirected)) if direct else list(all_paths(I.n,I.E,I.M,I.undirected))
    st['paths_generated']=len(P);st['path_seconds']=perf_counter()-t;t=perf_counter()
    st['eligible_paths']=sum(sum(I.L[i] for i in p)<=I.lam for p in P)
    R=preprocess(P,I.M,I.L,I.C,I.d,I.lam,I.B) if reductions else raw_system(P,I)
    st['prep_seconds']=perf_counter()-t
    if R is None:return set(),st
    st['retained_paths']=len(R.P)
    t=perf_counter();Q=set()
    if recursive:
        Q=recursive_alloc(I,R,st,cost_bound)
    else:
        gen={'cat':cat,'fb':fb,'q':knuth_q}[generator]
        if incremental:
            X=[0]*I.m;v=0;K=0;active=R.hi_cost>I.B
            def change(j,delta):
                nonlocal v,K
                st['coordinate_changes']+=1
                for i in R.P[j]:
                    old=X[i];new=old+delta;X[i]=new
                    v+=int(new>I.M[i])-int(old>I.M[i]);st['arc_updates']+=1
                if active:K+=R.C[j]*delta
            for F in gen(R.U,I.d,change):
                st['visited_allocations']+=1
                if v==0 and (not active or K<=I.B):
                    st['feasible_allocations']+=1;Q.add(tuple(X))
        else:
            for F in gen(R.U,I.d):
                st['visited_allocations']+=1
                X=[0]*I.m;K=0
                for p,c,f in zip(R.P,R.C,F):
                    if f:
                        K+=c*f
                        for i in p:X[i]+=f;st['arc_updates']+=1
                if K<=I.B and all(x<=m for x,m in zip(X,I.M)):
                    st['feasible_allocations']+=1;Q.add(tuple(X))
    st['enumeration_seconds']=perf_counter()-t;st['distinct_candidates']=len(Q);t=perf_counter()
    A=minima(I,Q,st,selective)
    st['minimality_seconds']=perf_counter()-t
    return A,st


CONFIGS={
    'our-cat':{},
    'our-rec':dict(recursive=True),
    'ab-fb-dense':dict(generator='fb',incremental=False,reductions=False,direct=False,selective=False),
    'ab-fb-inc':dict(generator='fb',reductions=False,direct=False,selective=False),
    'ab-q-inc':dict(generator='q',reductions=False,direct=False,selective=False),
    'ab-cat-raw':dict(reductions=False,direct=False,selective=False),
    'ab-cat-bound':dict(direct=False,selective=False),
    'ab-cat-path':dict(selective=False),
    'ab-rec-raw':dict(recursive=True,cost_bound=False,reductions=False,direct=False),
    'ab-rec-reduced':dict(recursive=True,cost_bound=False),
    # Full Q substituted for CAT under identical reductions/consumer, stronger matched baseline.
    'ab-q-full':dict(generator='q'),
}


def solve(I,method):
    if method in ("niu22","niu22-df"):
        from niu22 import niu
        return niu(I,adapt=method=="niu22-df")
    if method in CONFIGS:return proposed(I,**CONFIGS[method])
    if method in ('xu24','xu24-cf','xu24-ci','xu21','xu21-d','xu24-ci-q'):
        return grouped(I,method,solver='q' if method=='xu24-ci-q' else 'fb')
    if method=='joint-ref':
        # General exact reference, not claimed as a literature algorithm.
        return proposed(I,generator='fb',incremental=False,reductions=False,direct=False,selective=False)
    if method=='fk19-d-model':
        # Optional model-level comparison: §5 Algorithm 3 of FK2019, cost-aware
        # model and path ordering; conventional implicit budget solver in place
        # of their separately cited 2016a subroutine (not a literal reproduction).
        assert I.dag
        st=metrics()
        if I.d==0:return result_zero(I,st)
        t=perf_counter();P=list(all_paths(I.n,I.E,I.M));st['paths_generated']=len(P);st['path_seconds']=perf_counter()-t;t=perf_counter()
        R=raw_system(P,I);st['eligible_paths']=st['retained_paths']=len(R.P) if R else 0;st['prep_seconds']=perf_counter()-t
        if R is None:return set(),st
        t=perf_counter();Q=set()
        if I.B<I.d*min(R.C):return Q,st
        for F in implicit_budget(R.U,R.C,I.d,I.B,st):
            st['visited_allocations']+=1;X=[0]*I.m
            for p,f in zip(R.P,F):
                if f:
                    for i in p:X[i]+=f;st['arc_updates']+=1
            if all(x<=m for x,m in zip(X,I.M)):
                st['feasible_allocations']+=1;Q.add(tuple(X))
        st['enumeration_seconds']=perf_counter()-t;st['distinct_candidates']=len(Q);return Q,st
    raise ValueError(f'Unknown method: {method}')
