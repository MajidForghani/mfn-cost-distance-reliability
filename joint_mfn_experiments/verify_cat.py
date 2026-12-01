"""Correctness tests only; no timings or performance comparison results."""
from itertools import product
from collections import defaultdict
from random import Random
from cat_generator import cat, joint_cat
from verify_benchmark import algorithm, paths, oracle


def exhaustive():
    systems=solutions=0
    for h in range(1,7):
        for M in product(range(4),repeat=h):
            groups=defaultdict(list)
            for F in product(*(range(u+1) for u in M)):groups[sum(F)].append(F)
            for d in range(sum(M)+2):
                got=[tuple(F) for F in cat(M,d,check_invariant=True)]
                assert got==groups[d],(M,d)
                systems+=1; solutions+=len(got)
    print(f'Exhaustive bounded-sum tests: {systems:,} systems, {solutions:,} solutions; all ordered sequences and stack invariants agree.')


def networks():
    rng=Random(20261126)
    cases=[(5,[(0,1),(0,2),(0,3),(1,3),(1,4),(2,3),(2,4),(3,4)],(3,2,2,1,2,1,3,2),(1,2,1,3,2,1,2,1),(2,3,1,2,1,3,2,1),6,6,24,True),
           (4,[(0,1),(0,2),(1,2),(2,1),(1,3),(2,3)],(1,)*6,(4,1,1,1,4,1),(1,)*6,2,6,6,False),
           (2,[(0,1),(0,1)],(1,1),(2,10),(10,2),1,5,5,False)]
    for t in range(90):
        n=rng.randint(3,5); undirected=t%3==2
        E=[(i,i+1) for i in range(n-1)]
        possible=[(i,j) for i in range(n) for j in range(n) if i!=j and (t%3==1 or i<j) and (i,j) not in E]
        rng.shuffle(possible);E+=possible[:rng.randint(0,4)]
        m=len(E); M=tuple(rng.randrange(3) for _ in E); L=tuple(rng.randrange(5) for _ in E);C=tuple(rng.randrange(6) for _ in E)
        cases.append((n,E,M,L,C,rng.randrange(4),rng.randrange(10),rng.randrange(15),undirected))
    checks=0
    for n,E,M,L,C,d,lam,B,undirected in cases:
        P=paths(n,E,undirected)
        actual=joint_cat(P,M,L,C,d,lam,B)
        assert actual==algorithm(P,M,L,C,d,lam,B),(n,E,M,L,C,d,lam,B)
        ok=oracle(n,E,L,C,d,lam,B,undirected)
        for X in product(*(range(u+1) for u in M)):
            assert ok(X)==any(all(a<=b for a,b in zip(Y,X)) for Y in actual[2])
            checks+=1
    print(f'Network integration: {len(cases)} cases, {checks:,} capacity states; all match independent residual-route feasibility and recursive enumeration.')

if __name__=='__main__':
    exhaustive(); networks()
