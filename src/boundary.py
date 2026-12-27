"""Integer rank contrasts and shared event-window certificates. Python standard library."""
from itertools import accumulate
import math

def ranks2(xs):
    if any(not math.isfinite(x) for x in xs): raise ValueError("nonfinite score")
    idx=sorted(range(len(xs)),key=xs.__getitem__)
    ans=[0]*len(xs); i=0
    while i<len(xs):
        j=i+1
        while j<len(xs) and xs[idx[i]]==xs[idx[j]]: j+=1
        for k in range(i,j): ans[idx[k]]=i+j+1
        i=j
    return ans

def segments(y):
    if set(y)!={0,1}: raise ValueError("binary labels with both classes required")
    p=[i for i,(a,b) in enumerate(zip([0]+y,y+[0])) if a!=b]
    return list(zip(p[::2],p[1::2]))

def prefix(w):return list(accumulate(w,initial=0))
def total(p,iv):return sum(p[b]-p[a] for a,b in iv)
def auc_gap(p,iv):
    k=sum(b-a for a,b in iv)
    return total(p,iv)/(2*k*(len(p)-1-k))

def bands(n,iv,pct,locks=()):
    if not 0<=pct<50 or int(pct)!=pct: raise ValueError('radius must be an integer percent below 50')
    if not iv or any(not 0<=a<b<=n for a,b in iv) or any(x[1]>=y[0] for x,y in zip(iv,iv[1:])) or iv==[(0,n)]:raise ValueError('bad nominal windows')
    out=[]
    for i,(a,b) in enumerate(iv):
        d=0 if i in locks else ((b-a)*pct)//100
        out.append((max(0,a-d),a+d,b-d,min(n,b+d)))
    return out

def _chain(p,domains,shift):
    # State is (last end, minimum signed numerator so far, back pointer).
    prev=[(-1,0,None)]
    for a,b,c,d in domains:
        k=0; bestprev=None; bestopen=None; new=[]
        # For fixed duration h, valid starts also satisfy c<=s+h<=d.
        starts=range(max(a,c-shift),min(b,d-shift)+1) if shift else range(a,b+1)
        it=iter(starts); x=next(it,None)
        for y in range(c,d+1):
            if shift: bestopen=None
            while x is not None and x<y and (not shift or x+shift<=y):
                while k<len(prev) and prev[k][0]<x:
                    if bestprev is None or prev[k][1]<bestprev[1]:bestprev=prev[k]
                    k+=1
                if bestprev is not None:
                    z=bestprev[1]-p[x]
                    if bestopen is None or z<bestopen[0]:bestopen=(z,x,bestprev[2])
                x=next(it,None)
            if bestopen is not None and (not shift or bestopen[1]+shift==y):
                new.append((y,bestopen[0]+p[y],(bestopen[1],y,bestopen[2])))
        prev=new
    if not prev:return None
    _,v,t=min(prev,key=lambda q:q[1]); out=[]
    while t is not None:
        a,b,t=t;out.append((a,b))
    return v,out[::-1]

def solve(p,iv,pct,locks=(),fixed=False):
    """Minimize signed numerator, not normalized gap. Return a realizing labeling."""
    n=len(p)-1
    dom=bands(n,iv,pct,locks)
    if fixed: return shifts(p,iv,dom)
    if len(dom)==1 and dom[0][0]==0 and dom[0][-1]==n:
        a,b,c,d=dom[0]
        opts=[_chain(p,[q],0) for q in [(1,b,c,d),(a,b,c,n-1)]]
        return min((o for o in opts if o is not None),key=lambda o:o[0])
    return _chain(p,dom,0)

def shifts(p,iv,dom):
    prev=[(-1,0,None)]
    for (s,t),(a,b,c,d) in zip(iv,dom):
        h=t-s; new=[]; k=0;best=None
        for x in range(max(a,c-h),min(b,d-h)+1):
            while k<len(prev) and prev[k][0]<x:
                if best is None or prev[k][1]<best[1]:best=prev[k]
                k+=1
            if best is not None: new.append((x+h,best[1]+p[x+h]-p[x],(x,x+h,best[2])))
        prev=new
    _,v,node=min(prev,key=lambda q:q[1]); out=[]
    while node is not None:
        a,b,node=node;out.append((a,b))
    return v,out[::-1]

def global_shift(p,iv,pct):
    d=min((b-a)*pct//100 for a,b in iv)
    return min(total(p,[(x+j,y+j) for x,y in iv]) for j in range(max(-iv[0][0],-d),min(len(p)-1-iv[-1][1],d)+1))

def free_bound(p,iv,pct):
    """Independent optional labels in the union of endpoint bands. Both classes required."""
    n=len(p)-1
    dom=bands(n,iv,pct)
    opt=set();core=set()
    for a,b,c,d in dom:
        opt.update(range(a,b));opt.update(range(c,d));core.update(range(b,c))
    opt-=core
    gain=[p[i+1]-p[i] for i in opt]
    v=sum(p[i+1]-p[i] for i in core)+sum(min(0,x) for x in gain)
    if len(core)+len(gain)==n and max(gain)<0: v-=max(gain)
    return v

def radius(p,iv,until=40):
    # Minimal integer percent admitting a strict reversal within the tested family.
    if solve(p,iv,until)[0]>=0:return None
    lo=-1; hi=until
    while lo+1<hi:
        mid=(lo+hi)//2
        if solve(p,iv,mid)[0]<0:hi=mid
        else:lo=mid
    return hi
