"""Niu et al. 2022, sections 3.1--3.5; DAG-only benchmark implementation."""
import networkx as nx
from generators import fb
from algorithms import metrics,deletion_lower,all_paths,result_zero
from time import perf_counter

def mincost(I,L,U):
    G=nx.MultiDiGraph(); demands=[0]*I.n;demands[0]=-I.d;demands[-1]=I.d
    for i,((a,b),l,u,c) in enumerate(zip(I.E,L,U,I.C)):
        demands[a]+=l;demands[b]-=l
        if u>l:G.add_edge(a,b,key=i,capacity=u-l,weight=c)
    for v,b in enumerate(demands):G.add_node(v,demand=b)
    if not G.number_of_edges():
        return (tuple(L),sum(x*c for x,c in zip(L,I.C))) if not any(demands) else None
    try:_,f=nx.capacity_scaling(G)
    except nx.NetworkXUnfeasible:return None
    Z=tuple(l+f[a].get(b,{}).get(i,0) for i,((a,b),l) in enumerate(zip(I.E,L)))
    return Z,sum(x*c for x,c in zip(Z,I.C))

def initial_boxes(I,L,U):
    outs=[i for i,(a,b) in enumerate(I.E) if a==0];ins=[i for i,(a,b) in enumerate(I.E) if b==I.n-1]
    rest=[i for i in ins if i not in outs];direct=set(ins)&set(outs)
    for f in fb([U[i]-L[i] for i in outs],I.d-sum(L[i] for i in outs)):
        a=L.copy();b=U.copy()
        for i,x in zip(outs,f):a[i]=b[i]=L[i]+x
        r=I.d-sum(a[i] for i in direct)-sum(L[i] for i in rest)
        for g in fb([U[i]-L[i] for i in rest],r):
            aa=a.copy();bb=b.copy()
            for i,x in zip(rest,g):aa[i]=bb[i]=L[i]+x
            yield aa,bb

def distance_feasible(I,X,stats):
    P=[p for p in all_paths(I.n,I.E,X) if sum(I.L[i] for i in p)<=I.lam]
    # Nondecreasing path index gives each multiset once. Iterative DFS of unit flows.
    stack=[(I.d,0,X)];seen=set()
    while stack:
        r,j,z=stack.pop();stats['distance_search_states']+=1
        if r==0:return True
        key=(r,j,z)
        if key in seen:continue
        seen.add(key)
        for k in range(j,len(P)):
            p=P[k]
            if all(z[i]>0 for i in p):
                a=list(z)
                for i in p:a[i]-=1
                stack.append((r-1,k,tuple(a)))
    return False

def niu(I,adapt=False):
    assert I.dag
    if not adapt:assert I.nonbinding_distance
    st=metrics();st.update(flow_solves=0,initial_boxes=0,distance_tests=0,distance_search_states=0,visited_allocations=None,feasible_allocations=None,feasible_scope='cost',paths_generated=None,eligible_paths=None,retained_paths=None)
    if not I.d:return {(0,)*I.m},dict(st,distinct_candidates=1)
    t=perf_counter();L=deletion_lower(I);U=[min(x,I.d) if a!=I.n-1 and b!=0 else 0 for (a,b),x in zip(I.E,I.M)]
    st['prep_seconds']=perf_counter()-t;Q=set();t=perf_counter()
    if any(l>u for l,u in zip(L,U)):return Q,st
    for box in initial_boxes(I,L,U):
        st['initial_boxes']+=1;stack=[box]
        while stack:
            l,u=stack.pop();st['search_nodes']+=1;st['flow_solves']+=1
            out=mincost(I,l,u)
            if out is None or out[1]>I.B:st['pruned_nodes']+=1;continue
            Z,c=out
            assert Z not in Q,'Disjoint partition failure'
            Q.add(Z)
            # All feasible d-flows on a DAG are acyclic and minimal.
            a=l.copy()
            for i,z in enumerate(Z):
                if z>a[i]:
                    b=u.copy();b[i]=z-1;stack.append((a.copy(),b));a[i]=z
    st['enumeration_seconds']=perf_counter()-t;st['distinct_candidates']=len(Q);t=perf_counter()
    if adapt and not I.nonbinding_distance:
        A=set()
        for X in Q:
            st['distance_tests']+=1
            if distance_feasible(I,X,st):A.add(X)
        Q=A
    st['minimality_seconds']=perf_counter()-t
    return Q,st
