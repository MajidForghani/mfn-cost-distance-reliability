"""Independent correctness checks for the V5 reductions and both variants.
No runtime comparison is performed. Standard library only.
"""
from itertools import product
from random import Random
from fractions import Fraction
from reduced_solver import preprocess, solve, eligible_paths, selective_minima
from verify_benchmark import algorithm, paths, oracle


def relaxations():
    rng=Random(20261127); count=0; queries=0
    for t in range(1500):
        k=rng.randint(1,7); U=[rng.randrange(5) for _ in range(k)]
        C=[rng.randrange(11) for _ in range(k)]
        if t%5==0: C=[Fraction(c,3) for c in C]
        d=rng.randrange(sum(U)+2); B=rng.randrange(35)
        if d==0: continue
        P=[(i,) for i in range(k)]; M=U; L=[0]*k
        ref=[F for F in product(*(range(u+1) for u in U)) if sum(F)==d and sum(c*f for c,f in zip(C,F))<=B]
        R=preprocess(P,M,L,C,d,0,B)
        if R is None: assert not ref; count+=1; continue
        for F in ref:
            assert all(F[p[0]]<=u for p,u in zip(R.P,R.U))
            assert all(F[i]==0 for i in range(k) if (i,) not in R.P)
            assert all(f>=lo for f,lo in zip(F,R.lower))
        for j in range(len(R.P)+1):
            groups={}
            for F in product(*(range(u+1) for u in R.U[j:])):
                v=sum(c*f for c,f in zip(R.C[j:],F)); r=sum(F)
                groups.setdefault(r,[]).append(v)
            for r,costs in groups.items():
                assert R.mincost(j,r)==min(costs)
                if j==0 and r==d: assert R.hi_cost==max(costs)
                queries+=1
        count+=1
    print(f'Relaxation checks: {count:,} systems, {queries:,} exact suffix cost queries.')


def networks():
    rng=Random(20261127)
    cases=[(5,[(0,1),(0,2),(0,3),(1,3),(1,4),(2,3),(2,4),(3,4)],(3,2,2,1,2,1,3,2),(1,2,1,3,2,1,2,1),(2,3,1,2,1,3,2,1),6,6,b,True) for b in (0,19,20,24,27,100)]
    cases.append((5,[(0,1),(0,2),(0,3),(1,3),(1,4),(2,3),(2,4),(3,4)],(3,2,2,1,2,1,3,2),(1,2,1,3,2,1,2,1),(2,3,1,2,1,3,2,1),2,6,6,True))
    cases.extend([(4,[(0,1),(0,2),(1,2),(2,1),(1,3),(2,3)],(1,)*6,(4,1,1,1,4,1),(1,)*6,2,6,b,False) for b in (5,6,7)])
    cases.append((4,[(0,1),(0,2),(1,2),(2,1),(1,3),(2,3)],(1,)*6,(4,1,1,1,4,1),(1,)*6,2,8,6,False))
    cases.append((2,[(0,1)]*6,(4,3,4,2,3,2),(0,)*6,(2,3,5,7,9,12),5,0,16,False))
    cases.extend([(2,[(0,1),(0,1)],(1,1),(2,10),(10,2),1,5,5,False),
                  (2,[],(),(),(),1,0,0,False), (2,[],(),(),(),0,0,0,True),
                  (2,[(0,1),(0,1)],(2,3),(0,1),(0,1),3,1,1,False),
                  (2,[(0,1),(0,1)],(2,3),(0,1),(Fraction(1,3),Fraction(2,3)),3,1,Fraction(4,3),False)])
    for t in range(300):
        n=rng.randint(3,5); undirected=t%3==2
        E=[(i,i+1) for i in range(n-1)]
        possible=[(i,j) for i in range(n) for j in range(n) if i!=j and (t%3==1 or i<j) and (i,j) not in E]
        rng.shuffle(possible); E+=possible[:rng.randint(0,4)]
        M=tuple(rng.randrange(3) for _ in E); L=tuple(rng.randrange(5) for _ in E); C=tuple(rng.randrange(6) for _ in E)
        if t%10==0: C=tuple(Fraction(c,3) for c in C)
        cases.append((n,E,M,L,C,rng.randrange(4),rng.randrange(10),rng.randrange(15),undirected))
    from cat_generator import cat
    n,E,M,L,C,d,lam,B,undirected=cases[6]
    P=paths(n,E,undirected)
    R=preprocess(P,M,L,C,d,lam,B)
    assert sum(1 for _ in cat(R.U,d))==5
    assert sum(1 for _ in cat([min(d,*(M[i] for i in p)) for p in P if sum(L[i] for i in p)<=lam],d))==24
    assert len(solve(n,E,M,L,C,d,lam,B,undirected)[2])==4
    checks=0; comparisons=0
    for n,E,M,L,C,d,lam,B,undirected in cases:
        P=paths(n,E,undirected); ref=algorithm(P,M,L,C,d,lam,B)
        for method in ('cat','recursive'):
            for supplied in (None,P):
                got=solve(n,E,M,L,C,d,lam,B,undirected,method=method,P=supplied)
                assert got==ref,(method,supplied,n,E,M,L,C,d,lam,B,got,ref)
                comparisons+=1
        ok=oracle(n,E,L,C,d,lam,B,undirected)
        for X in product(*(range(u+1) for u in M)):
            assert ok(X)==any(all(y<=x for y,x in zip(Y,X)) for Y in ref[2])
            checks+=1
    print(f'Network checks: {len(cases):,} scenarios, {comparisons:,} variant/reference comparisons, {checks:,} capacity states.')


if __name__=='__main__':
    relaxations(); networks(); print('All V5 reduction and integration checks passed.')
