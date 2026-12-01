"""Reference implementation of Procedure CAT in Version 4.
Callbacks receive changes in original coordinate indices (zero-based).
The generator yields the same mutable vector at each visit; copy only if needed.
"""
from typing import Callable, Iterator, Sequence


def cat(bounds: Sequence[int], d: int, on_change: Callable[[int,int],None] | None = None,
        *, check_invariant: bool = False) -> Iterator[list[int]]:
    if d < 0 or any(u < 0 for u in bounds):
        raise ValueError('Nonnegative integer bounds and demand required')
    F = [0]*len(bounds)
    if d == 0:
        yield F
        return
    active = [i for i,u in enumerate(bounds) if u > 0]
    U = [bounds[i] for i in active]
    k = len(U)
    if not k or d > sum(U):
        return
    S = [0]*(k+1)
    for j in range(k-1,-1,-1):
        S[j] = U[j]+S[j+1]
    f = [0]*k
    def put(j,value):
        delta = value-f[j]
        if delta:
            f[j] = value
            F[active[j]] = value
            if on_change is not None:
                on_change(active[j],delta)
    rem=d; b=k-1
    while rem>U[b]:
        put(b,U[b]); rem-=U[b]; b-=1
    put(b,rem)
    if k==1:
        yield F
        return
    r=k-1
    end=min(k-3,b if f[b]<U[b] else b-1)
    I=[(0,end)] if end>=0 else []
    def verify():
        if check_invariant:
            assert sum(f)==d and all(0<=x<=u for x,u in zip(f,U))
            assert f[r]>0 and not any(f[r+1:])
            assert [i for lo,hi in I for i in range(lo,hi+1)] == [i for i in range(min(r,k-2)) if f[i]<U[i]]
    verify()
    yield F
    while True:
        if r==k-1 and f[k-2]<U[k-2]:
            for _ in range(min(U[k-2]-f[k-2],f[k-1])):
                put(k-2,f[k-2]+1); put(k-1,f[k-1]-1)
                if f[k-1]==0: r=k-2
                verify(); yield F
        if not I:
            return
        lo,j=I.pop()
        if lo<j:I.append((lo,j-1))
        R=S[j+1]-S[r]+f[r]-1
        put(j,f[j]+1)
        if R==0:
            for q in range(j+1,r+1):put(q,0)
            r=j
        elif R<=S[r+1]:
            for q in range(j+1,r+1):put(q,0)
            rem=R;b=k-1
            while rem>U[b]:
                put(b,U[b]);rem-=U[b];b-=1
            put(b,rem)
        else:
            b=j+1
            while R<=S[b+1]:
                put(b,0);b+=1
            put(b,R-S[b+1])
            for q in range(max(r,b+1),k):put(q,U[q])
        if R>0:
            r=k-1
            lo=j if f[j]<U[j] else j+1
            hi=min(k-3,b if f[b]<U[b] else b-1)
            if lo<=hi:
                if I and I[-1][1]+1==lo: I[-1]=(I[-1][0],hi)
                else:I.append((lo,hi))
        verify(); yield F


def joint_cat(P,M,L,C,d,lam,B):
    """Return (feasible allocation count, distinct induced vectors, minimal vectors).
    P contains simple paths represented by zero-based arc indices.
    """
    bounds=[min(d,*(M[i] for i in path)) if sum(L[i] for i in path)<=lam else 0 for path in P]
    costs=[sum(C[i] for i in path) for path in P]
    X=[0]*len(M); v=0; K=0
    def change(j,delta):
        nonlocal v,K
        for i in P[j]:
            old=X[i]; new=old+delta
            v+=int(new>M[i])-int(old>M[i]);X[i]=new
        K+=costs[j]*delta
    q=0; S=set()
    for F in cat(bounds,d,change):
        if v==0 and K<=B:
            q+=1;S.add(tuple(X))
    A={x for x in S if not any(y!=x and all(a<=b for a,b in zip(y,x)) for y in S)}
    return q,S,A
