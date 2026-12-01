"""Independent bounded composition generators. No CAT calls in FB or Q.
All visits expose a mutable vector; consumer must copy if retaining it.
"""

def fb(bounds,d,change=None):
    """FB 2015 / Forghani-elahabad--Mahdavi-Amiri 2016, Algorithm 1.
    Right-to-left scan, reset, increment pivot, refill. Feasibility guard added.
    With callback, report all actual changes, including resets and refills.
    """
    h=len(bounds); f=[0]*h
    if d<0 or d>sum(bounds): return
    if d==0:
        yield f; return
    def put(i,x):
        old=f[i]; f[i]=x
        if change is not None and x!=old: change(i,x-old)
    r=d
    while True:
        i=h-1
        while r:
            v=min(r,bounds[i]);put(i,v);r-=v;i-=1
        yield f
        i=h-1
        while i>0:
            r+=f[i];put(i,0);i-=1
            if f[i]<bounds[i] and r:
                put(i,f[i]+1);r-=1;break
        else: return


def knuth_q(bounds,d,change=None):
    """Knuth TAOCP 7.2.1.3, Algorithm Q (bounded compositions).
    Independent translation of Q1--Q7, positive active bounds and edge-case guard.
    Knuth indexes from the right; we maintain the caller's left-to-right vector.
    Q uses a specialized transfer step, not CAT's interval stack/suffix sums.
    Source: pre-fascicle 2C, solution to exercise 59, p.47; edition numbering varies.
    """
    h=len(bounds); f=[0]*h
    if d<0 or d>sum(bounds): return
    if d==0: yield f; return
    idx=[i for i in range(h-1,-1,-1) if bounds[i]>0]
    m=[bounds[i] for i in idx]; k=len(m); q=[0]*k
    def put(j,x):
        old=q[j]; q[j]=x; f[idx[j]]=x
        if change is not None and x!=old: change(idx[j],x-old)
    r=d
    # Q2 (redistribute) is used initially and after a general carry.
    while True:
        j=0
        while r>m[j]:
            put(j,m[j]);r-=m[j];j+=1
        put(j,r)
        while True:
            yield f
            if j>0 and q[0]>0:
                # Q7: move one unit from the saturated block's right neighbor.
                while j<k and q[j]==m[j]: j+=1
                if j==k: return
                put(j,q[j]+1);j-=1;put(j,q[j]-1)
                if j==0 and q[0]==0: j=1
                continue
            # Q4--Q6: pick up the available suffix, then advance a digit.
            if j==0:
                r=q[0]-1;j=1
            else:
                r=q[j]-1;put(j,0);j+=1
            while j<k and q[j]==m[j]:
                r+=m[j];put(j,0);j+=1
            if j==k:return
            put(j,q[j]+1)
            if r==0:
                put(0,0);continue
            break


def implicit_budget(bounds,costs,d,B,stats=None):
    """Conventional bounded prefix search for cost-aware model (not CAT).
    Optional auxiliary comparator, not asserted to reproduce an unavailable subroutine.
    Iterative traversal to avoid recursion-depth failure on path-rich networks.
    """
    h=len(bounds); S=[0]*(h+1); f=[0]*h
    for i in range(h-1,-1,-1):S[i]=S[i+1]+bounds[i]
    if d>S[0] or d<0 or B<0:return
    if d==0:yield f;return
    def choices(j,r,b):
        if stats is not None:stats['search_nodes']+=1
        if j==h or r>S[j] or b<0:return iter(())
        hi=min(bounds[j],r,b//costs[j] if costs[j] else r)
        return iter(range(max(0,r-S[j+1]),hi+1))
    stack=[(0,d,B,choices(0,d,B))]
    while stack:
        j,r,b,it=stack[-1]
        try:x=next(it)
        except StopIteration:
            f[j]=0;stack.pop();continue
        f[j]=x; rem=r-x; budget=b-x*costs[j]
        if rem==0:
            yield f
        elif j+1<h:stack.append((j+1,rem,budget,choices(j+1,rem,budget)))
