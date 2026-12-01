"""Independent checks of all timed implementations, not speed benchmarks."""
from itertools import product
from collections import defaultdict
from random import Random
from algorithms import Instance,solve,CONFIGS,all_paths,distance_redundancy
from generators import fb,knuth_q
from cat_generator import cat
from verify_benchmark import paths,algorithm,oracle
from instances import published_networks

def main():
    systems=solutions=0
    for h in range(7):
        for U in product(range(4),repeat=h):
            ref=defaultdict(list)
            for F in product(*(range(u+1) for u in U)):ref[sum(F)].append(F)
            for d in range(sum(U)+2):
                for gen in (fb,knuth_q,cat):
                    state=[0]*h;out=[]
                    def change(i,z):state[i]+=z
                    for F in gen(U,d,change):
                        assert F==state,(gen.__name__,U,d,F,state);out.append(tuple(F))
                    assert out==ref[d],(gen.__name__,U,d)
                systems+=1;solutions+=len(ref[d])
    print(f'{systems} bounded systems, {solutions} solutions per generator: ordered outputs and delta callbacks agree.',flush=True)
    rng=Random(32126);checks=0;states=0
    for z in range(200):
        n=rng.randint(2,5);und=z%3==2;E=[(i,i+1) for i in range(n-1)];pool=[(i,j) for i in range(n-1) for j in range(1,n) if i!=j and (z%3==1 or i<j)];rng.shuffle(pool);E+=pool[:rng.randrange(4)];m=len(E);M=[rng.randrange(3) for _ in E];L=[rng.randrange(4) for _ in E];C=[rng.randrange(5) for _ in E];d=rng.randrange(4);D=rng.randrange(9);B=rng.randrange(13)
        I=Instance(str(z),n,E,M,L,C,d,D,B,und);ref=algorithm(paths(n,E,und),M,L,C,d,D,B)[2];ms=list(CONFIGS)+['joint-ref']
        if I.dag:ms+=['xu24-cf','xu24-ci','xu24-ci-q','xu21-d','niu22-df','fk19-d-model']
        for method in ms:
            got,_=solve(I,method);assert got==ref,(I,method,got,ref);checks+=1
        test=oracle(n,E,L,C,d,D,B,und)
        for X in product(*(range(u+1) for u in M)):
            assert test(X)==any(all(y<=x for y,x in zip(Y,X)) for Y in ref);states+=1
    print(f'200 network scenarios, {checks} algorithm/reference checks, {states} independent state checks.',flush=True)
    name,n,E,M,L=published_networks()[0];I=Instance(name,n,E,M,L,[0]*len(E),2,12,0);A,_=solve(I,'xu24');assert len(A)==15
    # Published Table 3 uses original coordinates excluding a6.
    expected=[(0,0,2,0,0,0,2,0,2),(0,0,2,0,0,0,1,1,1),(0,0,2,0,0,0,0,2,0),(0,1,1,0,0,1,1,0,1),(0,1,1,0,0,1,0,1,0),(0,2,0,0,0,2,0,0,0),(1,0,1,1,0,1,1,0,1),(1,0,1,1,0,1,0,1,0),(1,0,1,0,1,0,1,1,1),(1,0,1,0,1,0,0,2,0),(1,1,0,1,0,2,0,0,0),(1,1,0,0,1,1,0,1,0),(2,0,0,2,0,2,0,0,0),(2,0,0,1,1,1,0,1,0),(2,0,0,0,2,0,0,2,0)]
    assert {x[:5]+(0,)+x[5:] for x in expected}==A
    name,n,E,M,L=published_networks()[1];P=list(all_paths(n,E,M))
    for D,a,b,c in [(650,23,0,0),(656,20,1,1),(900,14,4,4),(1100,5,12,8),(1515,0,36,16),(1850,0,36,28),(2078,0,36,36),(2080,0,36,36)]:
        I=Instance(name,n,E,M,L,[0]*len(E),1,D,0);mask=distance_redundancy(I);assert (sum(x==0 for x in mask),len(list(all_paths(n,E,mask))),sum(sum(L[i] for i in p)<=D for p in P))==(a,b,c)
    print('Xu 2024 Tables 3 and 5: exact 15-vector set and all 8 path/arc-count rows reproduced.',flush=True)
    I=Instance('niu-example',4,[(0,1),(0,2),(1,2),(1,3),(2,3)],[3,2,1,2,2],[1]*5,[3,1,1,1,3],3,5,14);A,_=solve(I,'niu22');assert A=={(1,2,0,1,2),(2,1,0,2,1)}
    print('Niu 2022 Table 2: both published vectors reproduced. All checks passed.',flush=True)
if __name__=='__main__':main()
