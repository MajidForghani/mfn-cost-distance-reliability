"""Verify the exact illustrative probabilities in Section 4.1 (standard library)."""
from verify_benchmark import algorithm, paths, oracle
from itertools import product
from fractions import Fraction
E=[(0,1),(0,2),(0,3),(1,3),(1,4),(2,3),(2,4),(3,4)]
M=(3,2,2,1,2,1,3,2); L=(1,2,1,3,2,1,2,1); C=(2,3,1,2,1,3,2,1)
P=paths(5,E,True); states=list(product(*(range(v+1) for v in M)))
for B,expected in [(19,(0,0)),(20,(1,16)),(23,(2,20)),(24,(4,26)),(26,(5,28)),(27,(6,29))]:
    _,_,A=algorithm(P,M,L,C,6,6,B); feasible=oracle(5,E,L,C,6,6,B,True)
    count=0
    for X in states:
        in_union=any(all(y<=x for y,x in zip(Y,X)) for Y in A)
        assert in_union==feasible(X)
        count+=in_union
    assert (len(A),count)==expected
    print(f'B={B}: {len(A)} vectors, {count}/{len(states)} states, R={Fraction(count,len(states))} ({count/len(states):.10f})')
