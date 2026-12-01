"""Reproducible study corpus. All lengths, costs, capacities are integers.
Published topologies/capacities/lengths are separate from synthetic costs.
No solver results or timing information are used to choose synthetic cases.
"""
from dataclasses import asdict, replace
from random import Random
from math import ceil
from algorithms import Instance, all_paths, maxflow
import json

SEED=20261126


def published_networks():
    # Xu et al. (2024), Fig. 4(I), Table 2, with original a1...a10 ordering.
    E4=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,4),(2,5),(3,4),(3,5),(4,5)]
    M4=[2]*10;L4=[2,5,2,2,5,10,2,5,3,2]
    # Xu et al. (2024), Fig. 5 and Table 4. s=0, nodes 1..11, t=12.
    E5=[(0,1),(0,2),(0,4),(1,3),(1,4),(2,3),(2,4),(2,6),(3,4),(3,5),(4,5),(4,11),(5,7),(5,8),(6,9),(6,11),(7,8),(7,9),(8,10),(9,10),(9,11),(10,12),(11,12)]
    M5=[3,2,4,2,3,2,3,2,2,3,2,2,2,3,4,3,2,4,3,2,3,2,4]
    L5=[221,222,221,223,212,221,223,211,213,214,215,223,216,214,102,231,200,419,211,212,359,232,212]
    # Xu et al. (2024), Fig. 6 and Table 7. s=0, nodes 1..9, t=10.
    E6=[(0,1),(0,2),(1,3),(1,4),(2,6),(3,5),(3,7),(4,7),(4,10),(5,6),(6,8),(6,9),(7,8),(8,9),(9,10)]
    M6=[5,2,4,2,3,3,2,2,2,3,2,3,2,4,5]
    L6=[354,129,137,277,711,162,239,302,863,249,756,1085,395,120,74]
    return [('xu-fig4',6,E4,M4,L4),('xu-fig5',13,E5,M5,L5),('xu-fig6',11,E6,M6,L6)]


def witness(P,M,C,d):
    """Greedy feasible allocation under given path list. Returns flow and cost.
    This is calibration only, not an optimization solver. May underpack.
    """
    res=M.copy();r=d;total=0
    for p in sorted(P,key=lambda p:(sum(C[i] for i in p),len(p),p)):
        f=min(r,*(res[i] for i in p))
        if f:
            for i in p:res[i]-=f
            r-=f;total+=f*sum(C[i] for i in p)
        if not r:break
    return d-r,total


def network_cases(name,n,E,M,L,C,und,*,target,lam=None,axes=True,general=False,family='synthetic',meta=None):
    """Set limits without solving a boundary-enumeration problem.
    Three/four cases share the same topology, demand and attributes. Demand is
    reduced to the greedy feasible packing if needed; never selected by solver speed.
    Tight budget = floor midpoint of simple lower bound and witness cost;
    it may be infeasible. Moderate budget = witness cost, guaranteed feasible.
    Nonbinding B = d*sum(C), nonbinding lambda = sum(L).
    """
    P=list(all_paths(n,E,M,und));assert P,'generator must make connected network'
    lengths=sorted(sum(L[i] for i in p) for p in P)
    if lam is None:lam=lengths[(len(lengths)-1)//2]
    eligible=[p for p in P if sum(L[i] for i in p)<=lam]
    if not eligible: # only possible for explicitly chosen infeasible published D
        return [Instance(name+'-infeasible',n,E,M,L,C,target,lam,target*sum(C),und,'general' if general else 'distance_only',family,dict(meta or {},budget_level='nonbinding',calibration='no eligible path',all_paths=len(P)))]
    d,WC=witness(eligible,M,C,target)
    if d==0:raise AssertionError('Positive-capacity path should carry one unit')
    low=d*min(sum(C[i] for i in p) for p in eligible)
    high=d*sum(C)
    tight=(low+WC)//2
    base=dict(meta or {},requested_demand=target,all_paths=len(P),distance_eligible_paths=len(eligible),witness_cost=WC,relaxed_simple_cost_lower=low,budget_calibration='greedy witness, not exact Bmin/Bmax')
    specs=[('joint-tight',lam,tight,'general' if general else 'joint_dag','tight'),('joint-witness',lam,WC,'general' if general else 'joint_dag','witness')]
    if axes and not general:
        specs += [('distance-only',lam,high,'distance_only','nonbinding'),('cost-only',sum(L),WC,'cost_only','witness')]
    return [Instance(name+'-'+suffix,n,E,M,L,C,d,D,B,und,suite,family,dict(base,budget_level=level)) for suffix,D,B,suite,level in specs]


def benchmark_cases(profile):
    out=[]
    for name,n,E,M,L in published_networks():
        # Deterministic NEW per-unit costs, not published in distance-only article.
        C=[1+((7*i+3*i*i+11*n)%9) for i in range(len(E))]
        Ds={'xu-fig4':[6,12,18],'xu-fig5':[900,1100,1515,1850,2078],'xu-fig6':[1800,2400,3200]}[name]
        demands={'xu-fig4':[1,2,3,4],'xu-fig5':[1,2,3,4,5],'xu-fig6':[1,2,3,4,5]}[name]
        if profile=='smoke':Ds=[12] if name=='xu-fig4' else [Ds[1]];demands=[2]
        elif profile=='pilot':Ds=[Ds[1],Ds[-1]];demands=[2,3]
        for D in Ds:
            for d in demands:
                # Keep exact original demand and distance for distance-only reproduction.
                stem=f'{name}-D{D}-d{d}'
                meta=dict(source='Xu et al. (2024), corresponding figure/table',cost_source='synthetic deterministic positive integers',budget_level='nonbinding',published_demand=d)
                out.append(Instance(stem+'-distance',n,E,M,L,C,d,D,d*sum(C),False,'distance_only','published',meta))
                P=list(all_paths(n,E,M));eligible=[p for p in P if sum(L[i] for i in p)<=D]
                # For joint cases preserve d even when no witness at that d exists.
                actual,wcost=witness(eligible,M,C,d)
                if actual==d:
                    lo=d*min(sum(C[i] for i in p) for p in eligible);budgets=[('tight',(lo+wcost)//2),('witness',wcost)]
                else:
                    # Same fixed demand: infeasibility not assumed from a failed greedy packing.
                    lo=d*min((sum(C[i] for i in p) for p in eligible),default=0);budgets=[('fallback',lo)]
                for level,B in budgets:
                    out.append(Instance(stem+'-joint-'+level,n,E,M,L,C,d,D,B,False,'joint_dag','published',dict(meta,budget_level=level,witness_flow=actual,witness_cost=wcost,calibration='greedy witness or simple lower bound')))
    # Main manuscript exact examples; no literature speed claims in the general suite.
    E=[(0,1),(0,2),(0,3),(1,3),(1,4),(2,3),(2,4),(3,4)];M=[3,2,2,1,2,1,3,2];L=[1,2,1,3,2,1,2,1];C=[2,3,1,2,1,3,2,1]
    for d,D,B in [(6,6,24),(2,6,6),(6,6,20),(6,6,19),(6,6,27)]:
        out.append(Instance(f'paper-fig1-{d}-{D}-{B}',5,E,M,L,C,d,D,B,True,'general','paper-example'))
    E=[(0,1),(0,2),(1,2),(2,1),(1,3),(2,3)]
    for D,B in [(6,6),(8,6),(6,5)]:out.append(Instance(f'paper-cycle-{D}-{B}',4,E,[1]*6,[4,1,1,1,4,1],[1]*6,2,D,B,False,'general','paper-example'))
    return out


def random_network(rng,n,m,cap,kind):
    # Chain ensures connectivity; no self-loops or duplicate arcs in synthetic cells.
    # Cyclic networks have an explicit internal 2-cycle. All source/sink paths simple.
    E=[(i,i+1) for i in range(n-1)]
    if kind=='cyclic' and n>=4:E.append((2,1))
    pool=[(i,j) for i in range(n-1) for j in range(1,n) if i!=j and (kind=='cyclic' or i<j) and (i,j) not in E]
    rng.shuffle(pool);E+=pool[:max(0,m-len(E))];E.sort()
    M=[rng.randint(1,cap) for _ in E];L=[rng.randint(1,9) for _ in E];C=[rng.randint(1,9) for _ in E]
    return E,M,L,C


def layered(rng,k,cap):
    n=2*k+2;E=[(0,1),(0,2)]+[(1+2*a+i,1+2*(a+1)+j) for a in range(k-1) for i in range(2) for j in range(2)]+[(n-3,n-1),(n-2,n-1)]
    M=[rng.randint(1,cap) for _ in E];L=[rng.randint(1,4) for _ in E];C=[rng.randint(1,8) for _ in E]
    return n,E,M,L,C


def build(profile='pilot',seed=SEED,reps=None):
    if profile not in ('smoke','pilot','full'):raise ValueError(profile)
    rng=Random(seed);out=benchmark_cases(profile)
    reps=({'smoke':1,'pilot':3,'full':12}[profile] if reps is None else reps)
    # Four predefined DAG cells, varied size/density/capacity, balanced topology counts.
    cells=[(8,14,2,2),(10,22,3,3),(14,32,3,4),(18,45,4,5)]
    if profile=='smoke':cells=cells[:2]
    for cell,(n,m,c,d) in enumerate(cells):
        for r in range(reps):
            E,M,L,C=random_network(rng,n,m,c,'dag')
            out+=network_cases(f'dag-c{cell}-r{r:03}',n,E,M,L,C,False,target=d,family=f'dag-c{cell}',meta={'cell':cell,'rep':r,'seed':seed})
    layers=[4,6,8,10] if profile=='full' else [4,6] if profile=='pilot' else [4]
    for k in layers:
        for r in range(max(1,reps//2)):
            n,E,M,L,C=layered(rng,k,3)
            out+=network_cases(f'layer{k}-r{r:03}',n,E,M,L,C,False,target=3,lam=sum(L) if r%2==0 else None,family=f'layer{k}',meta={'layers':k,'rep':r,'seed':seed})
    for kind in ('cyclic','undirected'):
        for n in ([6,8,10] if profile=='full' else [6,8] if profile=='pilot' else [6]):
            for r in range(max(1,reps//2)):
                E,M,L,C=random_network(rng,n,2*n,3,kind)
                out+=network_cases(f'{kind}{n}-r{r:03}',n,E,M,L,C,kind=='undirected',target=3,axes=False,general=True,family=f'{kind}{n}',meta={'rep':r,'seed':seed})
    # Infeasible joint constraint example with each separate constraint feasible.
    out.append(Instance('paper-separate-constraints',2,[(0,1),(0,1)],[1,1],[2,10],[10,2],1,5,5,False,'joint_dag','paper-example',{'budget_level':'infeasible'}))
    # Extra general cells, predetermined independently of observed solver times.
    if profile=='full':
        for kind in ('cyclic','undirected'):
            for n in (12,14):
                for r in range(max(1,reps//3)):
                    E,M,L,C=random_network(rng,n,2*n+4,4,kind)
                    out+=network_cases(f'{kind}{n}-r{r:03}',n,E,M,L,C,kind=='undirected',target=4,axes=False,general=True,family=f'{kind}{n}',meta={'rep':r,'seed':seed})
    # Controlled output-rich families: internally disjoint two-arc routes.
    for k in ([6,10,14] if profile=='full' else [6] if profile=='pilot' else [4]):
        for und in (False,True):
            n=k+2; E=[e for j in range(1,k+1) for e in ((0,j),(j,n-1))]
            M=[2]*len(E); L=[1]*len(E); C=[c for j in range(k) for c in (1,1+j%5)]
            out+=network_cases(f'routes{k}-{int(und)}',n,E,M,L,C,und,target=min(k,5),lam=2,axes=not und,general=und,family='disjoint-routes',meta={'rep':0})
    # Broaden budgets for each joint/general base, using a capacity-aware
    # relaxed maximum cost (not the maximum cost of actual boundary vectors).
    extra=[]; seen_base=set()
    for I in out:
        if I.suite not in ('joint_dag','general') or I.family=='paper-example':continue
        key=(I.n,tuple(I.E),tuple(I.M),tuple(I.L),tuple(I.C),I.undirected,I.d,I.lam)
        if key in seen_base:continue
        seen_base.add(key)
        P=[p for p in all_paths(I.n,I.E,I.M,I.undirected) if sum(I.L[i] for i in p)<=I.lam]
        flow,wc=witness(P,I.M,I.C,I.d)
        if flow!=I.d:continue
        r=I.d; hi=0
        for c,u in sorted(((sum(I.C[i] for i in p),min(I.M[i] for i in p)) for p in P),reverse=True):
            z=min(r,u);hi+=z*c;r-=z
            if not r:break
        assert not r and hi>=wc
        stem=I.id+'-expanded'
        for num in (1,2,3):
            B=wc+(hi-wc)*num//4
            extra.append(replace(I,id=f'{stem}-q{num}',B=B,meta=dict(I.meta,budget_level=f'witness-to-relaxed-max-{num}/4',witness_cost=wc,relaxed_max_cost=hi)))
    out+=extra
    # Deduplicate ordered mathematical inputs within each suite; preserve aliases.
    unique={}
    for I in out:
        key=(I.suite,I.n,tuple(I.E),tuple(I.M),tuple(I.L),tuple(I.C),I.undirected,I.d,I.lam,I.B)
        if key in unique:unique[key].meta.setdefault('aliases',[]).append(I.id)
        else:unique[key]=I
    out=list(unique.values())
    assert len({I.id for I in out})==len(out)
    return out


def ablation_cases(cases,profile):
    # Predeclared subset, not selected on timings/outcomes. Include general support.
    out=[]
    for I in cases:
        if I.family=='paper-example':out.append(I);continue
        if I.family=='published':
            if I.suite=='joint_dag' and (I.id.endswith('-joint-witness') or I.id.endswith('-q2')) and ('-D12-d2-' in I.id or '-D1100-d3-' in I.id or '-D1850-d3-' in I.id or '-D2400-d3-' in I.id):out.append(I)
            continue
        if '-expanded-' in I.id and not I.id.endswith('-q2'):continue
        rep=I.meta.get('rep',0)
        if I.suite=='joint_dag' and rep<({'smoke':1,'pilot':2,'full':3}[profile]):out.append(I)
        elif I.suite=='general' and rep<({'smoke':1,'pilot':1,'full':2}[profile]):out.append(I)
    return out


def generator_cases(profile):
    rng=Random(SEED+77)
    C=[]
    def add(id,U,d):C.append(dict(id=id,bounds=list(U),d=d,suite='generator',family='bounded-composition'))
    for h in ([20,100,1000] if profile!='smoke' else [20,100]):
        add(f'binary-{h}-low',[1]*h,1);add(f'binary-{h}-high',[1]*h,h-1)
        if h<=100:add(f'binary-{h}-d2',[1]*h,2);add(f'binary-{h}-high2',[1]*h,h-2)
    add('binary12-middle',[1]*12,6);add('uniform3-h8-d12',[3]*8,12)
    add('heterogeneous-h30-d3',[rng.randint(1,5) for _ in range(30)],3)
    U=[rng.randrange(4) for _ in range(60)];add('zeros-h60-low',U,2);add('zeros-h60-high',U,sum(U)-2)
    if profile=='full':
        add('binary500-d2',[1]*500,2);add('uniform2-h60-d3',[2]*60,3);add('uniform2-h60-high',[2]*60,117)
        add('binary1000-d2',[1]*1000,2);add('binary22-middle',[1]*22,11);add('uniform3-h12-d18',[3]*12,18)
        U=[rng.randrange(5) for _ in range(2000)];add('heterogeneous-h2000-low',U,1);add('heterogeneous-h2000-high',U,sum(U)-1)
    return C


if __name__=='__main__':
    from collections import Counter
    for name,n,E,M,L in published_networks():
        P=list(all_paths(n,E,M));print(name,len(P),maxflow(n,E,M))
        if name=='xu-fig5':
            for d in [650,656,900,1100,1515,1850,2078,2080]:
                I=Instance(name,n,E,M,L,[0]*len(E),1,d,0)
                from algorithms import distance_redundancy
                mask=distance_redundancy(I)
                print(d,sum(x==0 for x in mask),len(list(all_paths(n,E,mask))),sum(sum(L[i] for i in p)<=d for p in P))
    for pr in ('smoke','pilot','full'):
        X=build(pr);print(pr,len(X),Counter(i.suite for i in X),'ablation:',len(ablation_cases(X,pr)))
