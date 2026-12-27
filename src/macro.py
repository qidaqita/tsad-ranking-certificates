"""Exact normalized paired AUROC with variable positive count and a common audit set."""
import itertools,math
from fractions import Fraction as Q
from boundary import bands,total,solve
import numpy as np
INF=1<<60

def extremum(p,iv,pct,locks=()):
    """Return exact minimum normalized gap and attaining windows. Signed prefix is twice midrank contrast."""
    n=len(p)-1
    if 4*n*n*(len(iv)+1)>=INF:raise OverflowError('increase integer precision')
    dom=bands(n,iv,pct,locks)
    endpoints=[pair for a,b,c,d in dom for pair in ((a,b),(c,d))]
    layers=[]; prev=[(-1,np.array([0],dtype=np.int64))]
    offset=0; width=1
    for j,(low,high) in enumerate(endpoints):
        sign=1 if j%2 else -1
        delta=min(sign*low,sign*high)
        nextoffset=offset+delta
        best=np.full(width,INF,dtype=np.int64)
        k=0;new=[]
        for t in range(low,high+1):
            while k<len(prev) and prev[k][0]<t:
                np.minimum(best,prev[k][1],out=best); k+=1
            if not k:continue
            vec=np.full(width+high-low,INF,dtype=np.int64)
            start=sign*t-delta
            # Saturated sentinel with ample separation from valid sums.
            vec[start:start+width]=best+sign*p[t]
            new.append((t,vec))
        width+=high-low
        offset=nextoffset;prev=new
        layers.append((offset,new))
    bottom=np.minimum.reduce([a for _,a in prev])
    opt=None
    for j,x in enumerate(bottom):
        k=j+offset
        if x>=INF//2 or not 0<k<n:continue
        val=Q(int(x),2*k*(n-k))
        if opt is None or val<opt[0]:opt=val,k
    if opt is None:raise ValueError('No two-class completion')
    val,k=opt
    right=n+1;coords=[]
    for i in reversed(range(len(layers))):
        off,rows=layers[i]
        _,t=min((row[k-off],t) for t,row in rows if t<right)
        coords.append(t);right=t;k-=(1 if i%2 else -1)*t
    coords.reverse(); w=list(zip(coords[::2],coords[1::2]))
    assert k==0 and val==ratio(p,w)
    return val,w

def ratio(p,iv):
    k=sum(b-a for a,b in iv)
    return Q(total(p,iv),2*k*(len(p)-1-k))

def free_ratio(p,iv,pct):
    d=bands(len(p)-1,iv,pct)
    certain=set(); uncertain=set()
    for a,b,c,e in d:
        certain.update(range(b,c));uncertain.update(range(a,b));uncertain.update(range(c,e))
    initial=sum(p[t+1]-p[t] for t in certain)
    optional=sorted(p[t+1]-p[t] for t in uncertain-certain)
    return min(Q(s,2*i*(len(p)-1-i)) for i,s in enumerate(itertools.accumulate(optional,initial=initial),len(certain)) if 0<i<len(p)-1)

def as_int(tables,margin=Q(0)):
    # One exact common denominator per challenger. Remove a per-file share of the target.
    q=len(next(iter(tables[0].values())))
    h=[math.lcm(*((v[j]-margin).denominator for tab in tables for v in tab.values())) for j in range(q)]
    return [{s:tuple(int((v[j]-margin)*h[j]) for j in range(q)) for s,v in tab.items()} for tab in tables],h

def certificate(tables,margin=Q(0),maxnodes=1000000):
    """Branch over file-local masks. Exact rival-wise suffix knapsacks provide optimistic upper bounds."""
    tabs,scales=as_int(tables,margin); size=len(tabs);q=len(scales)
    full=[max(t,key=len) for t in tabs]; maxcost=sum(map(len,full))
    if min(sum(t[c][j] for t,c in zip(tabs,full)) for j in range(q))<=0:
        return dict(k=None,reason='nominal fails margin')
    def vecadd(u,v):return tuple(a+b for a,b in zip(u,v))
    # Removing a rival whose worst sum already clears the target is exact.
    active=[j for j in range(q) if sum(t[()][j] for t in tabs)<=0]
    if not active:return dict(k=0,locks=[()]*size,active=[],nodes=0,lower=0)
    idx=sorted(range(size),key=lambda i:-max((tabs[i][full[i]][j]-tabs[i][()][j])/scales[j] for j in active))
    ini=(0,)*len(active)
    keep=[]
    for i in idx:
        tab={s:tuple(v[j] for j in active) for s,v in tabs[i].items()}
        opts=[(s,v) for s,v in tab.items() if not any((len(t),t)<(len(s),s) and all(x>=y for x,y in zip(w,v)) for t,w in tab.items())]
        keep.append(sorted(opts,key=lambda it:-len(it[0])))
    up=[None]*(size+1)
    up[size]=[ini]*(maxcost+1)
    for i in reversed(range(size)):
        up[i]=[tuple(max(v[j]+up[i+1][b-len(s)][j] for s,v in keep[i] if len(s)<=b)
                     for j in range(len(active))) for b in range(maxcost+1)]
    low=next(b for b in range(maxcost+1) if min(up[0][b])>0)
    nodes=0
    def rec(i,b,z):
        nonlocal nodes
        nodes+=1
        if nodes>maxnodes:raise RuntimeError('budget exhausted, optimum unknown')
        if any(a+h<=0 for a,h in zip(z,up[i][b])):return None
        if i==size:return []
        for s,v in keep[i]:
            if len(s)>b:continue
            ans=rec(i+1,b-len(s),vecadd(z,v))
            if ans is not None:return [s]+ans
        return None
    for b in range(low,maxcost+1):
        ans=rec(0,b,ini)
        if ans is None:continue
        choices=[None]*size
        for i,s in zip(idx,ans):choices[i]=s
        assert sum(map(len,choices))==b
        assert min(sum(t[c][j] for t,c in zip(tabs,choices)) for j in range(q))>0
        return dict(k=b,locks=choices,active=active,nodes=nodes,lower=low)
    raise AssertionError('all locked is feasible')
