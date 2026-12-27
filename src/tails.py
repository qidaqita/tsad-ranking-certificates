"""Exact variable tail-length certificates for disjoint full windows.
Each triple is (first positive, end of cause, end of effect), exclusive ends.
Rows are indexed by locks on positive-length tails only.
"""
import itertools,math,time
import numpy as np
from fractions import Fraction as Q
from boundary import prefix,ranks2
from macro import certificate
from bisect import bisect_right,bisect_left
def masks(m):
    for k in range(m+1):yield from itertools.combinations(range(m),k)
def independent_auc(x,events,removed):
    pos=[False]*len(x)
    for (a,b,c),r in zip(events,removed,strict=True):
        assert a<b<=c-r<=c
        pos[a:c-r]=[True]*(c-r-a)
    neg=sorted(a for a,p in zip(x,pos) if not p)
    return Q(sum(bisect_left(neg,a)+bisect_right(neg,a) for a,t in zip(x,pos) if t),2*len(neg)*sum(pos))
def contrast(p,events,deadline=math.inf):
    n=len(p)-1
    assert all(0<=a<b<=c<=n for a,b,c in events)
    assert all(x[2]<y[0] for x,y in zip(events,events[1:]))
    assert 8*n*n*(len(events)+1)<(1<<60)
    nominal=sum(p[c]-p[a] for a,b,c in events)
    P=sum(c-a for a,b,c in events)
    assert 0<P<n
    def den(r):return 2*(P-r)*(n-P+r)
    tails=[np.array([p[c-k]-p[c] for k in range(c-b+1)],dtype=np.int64) for _,b,c in events if b<c]
    indices=[i for i,(_,b,c) in enumerate(events) if b<c]
    m=len(tails)
    if m>12:raise RuntimeError('budget limit on masks')
    if 8*(1<<m)*(1+sum(len(t) for t in tails))>800_000_000:raise RuntimeError('tail cache memory budget')
    # Min-plus convolution on removed counts. Every value 0..length occurs.
    states={():np.zeros(1,dtype=np.int64)}
    for I in masks(m):
        if not I:continue
        if time.perf_counter()>deadline:raise TimeoutError()
        idx=I[-1];a=states[I[:-1]];b=tails[idx]
        vec=np.full(len(a)+len(b)-1,1<<60,dtype=np.int64)
        if len(a)<len(b):a,b=b,a
        for i,v in enumerate(b):
            part=vec[i:i+len(a)]
            np.minimum(part,a+v,out=part)
        states[I]=vec
    def trace(I,r):
        y=[0]*len(events)
        for k in range(len(I),0,-1):
            j=I[k-1];a=states[I[:k-1]];b=tails[j]
            t=next(t for t in range(max(0,r-len(a)+1),min(len(b),r+1)) if b[t]+a[r-t]==states[I[:k]][r])
            y[indices[j]]=t
            r-=t
        assert r==0
        return y
    table={}; ends={};plug={};witnesses={}
    # Enumerate joint binary end states once. A lock forces the respective removal to zero.
    binary={}
    for J in masks(m):
        nrem=sum(len(tails[j])-1 for j in J)
        binary[J]=Q(nominal+sum(int(tails[j][-1]) for j in J),den(nrem))
    for S in masks(m):
        if time.perf_counter()>deadline:raise TimeoutError()
        I=tuple(j for j in range(m) if j not in S)
        vec=states[I]
        r=min(range(len(vec)),key=lambda x:Q(nominal+int(vec[x]),den(x)))
        v=Q(nominal+int(vec[r]),den(r))
        w=trace(I,r)
        assert Q(sum(p[c-t]-p[a] for (a,b,c),t in zip(events,w)),den(sum(w)))==v
        assert all(not w[indices[j]] for j in S)
        table[S]=v;witnesses[S]=w
        z=int(np.argmin(vec));plug[S]=Q(nominal+int(vec[z]),den(z))
        ends[S]=min(binary[tuple(I[j] for j in sub)] for sub in masks(len(I)))
        assert v<=min(plug[S],ends[S])<=binary[()]
    opt=sorted(p[t]-p[t+1] for a,b,c in events for t in range(b,c))
    relaxed=min(Q(x,den(k)) for k,x in enumerate(itertools.accumulate(opt,initial=nominal)))
    assert relaxed<=table[()]
    return dict(exact=table,binary=ends,plug=plug,root=binary[tuple(range(m))],free=relaxed,nominal=binary[()],
                witnesses=witnesses,variable=indices)
def aggregate(tables,locks):
    return tuple(sum(v,Q(0))/len(tables) for v in zip(*(t[tuple(s)] for t,s in zip(tables,locks,strict=True))))
def additive(T):
    return {s:tuple(b+sum((T[(i,)][j]-b for i in s),Q(0)) for j,b in enumerate(T[()])) for s in T}
def audit(T,reference,delta=Q(0)):
    try:a=certificate(T,delta)
    except RuntimeError as exc:return dict(status='unresolved',error=str(exc))
    if a['k'] is None:return dict(status='nominal_infeasible')
    y=aggregate(T,a['locks'])
    v=aggregate(reference,a['locks'])
    assert min(y)>delta and sum(map(len,a['locks']))==a['k']
    return dict(status='optimal',k=a['k'],locks=a['locks'],predicted=min(y),actual=min(v),confirmed=min(v)>delta,nodes=a['nodes'])
def panel(cases):
    if not cases:return dict(status='no files')
    K=len(cases[0]['X'])
    nominal=[]
    for c in cases:
        y=[0]*len(c['events'])
        nominal.append([independent_auc(x,c['events'],y) for x in c['X']])
    means=[sum(col)/len(cases) for col in zip(*nominal)]
    a,*R=sorted(range(K),key=lambda j:-means[j])
    base=dict(ids=[c['name'] for c in cases],means=means,nominal=nominal,order=[a,*R])
    if means[a]==means[R[0]]:return dict(base,status='tie')
    details=[];T={key:[] for key in ('exact','binary','plug','additive')}
    for d,c in enumerate(cases):
        until=time.perf_counter()+900
        rank=[ranks2(x) for x in c['X']]
        pairs=[]
        for j in R:
            h=prefix([x-y for x,y in zip(rank[a],rank[j])])
            u=contrast(h,c['events'],until)
            assert u['nominal']==nominal[d][a]-nominal[d][j]
            w=u['witnesses'][()]
            assert independent_auc(c['X'][a],c['events'],w)-independent_auc(c['X'][j],c['events'],w)==u['exact'][()]
            pairs.append(u)
        for key in ['exact','binary','plug']:
            T[key].append({S:tuple(u[key][S] for u in pairs) for S in pairs[0]['exact']})
        T['additive'].append(additive(T['exact'][-1]))
        details.append(dict(events=c['events'],variable=pairs[0]['variable'],id=c['name'],n=len(c['X'][0]),
                            nonadditive=T['additive'][-1]!=T['exact'][-1],root=[u['root'] for u in pairs],
                            free=[u['free'] for u in pairs],masks=[dict(locks=s,gaps=val,removals=[u['witnesses'][s] for u in pairs],
                            binary=T['binary'][-1][s],plug=T['plug'][-1][s]) for s,val in T['exact'][-1].items()]))
    metrics={key:aggregate(t,[()]*len(t)) for key,t in T.items()}
    for key in ['root','free']:metrics[key]=tuple(sum(v)/len(details) for v in zip(*(d[key] for d in details)))
    # A numerator witness after re-normalization need not improve after locking.
    # The minimum over witnesses from every stricter mask is a feasible upper bound.
    def closure(table):
        out=table.copy()
        for s in sorted(table,key=len,reverse=True):
            for i in s:
                prev=tuple(k for k in s if k!=i)
                out[prev]=tuple(map(min,out[prev],out[s]))
        return out
    T['plug_closure']=[closure(t) for t in T.pop('plug')]
    methods={k:audit(t,T['exact']) for k,t in T.items()}
    grid=sorted(set(range(0,301,25))|{5,10,20,320,350})
    curve=[dict(threshold=h,**audit(T['exact'],T['exact'],Q(h,10000))) for h in grid]
    for z in curve:
        if 'k' not in z:continue
        for c,det,locks in zip(cases,details,z['locks']):
            mask=next(m for m in det['masks'] if m['locks']==tuple(locks))
            for j,w,v in zip(R,mask['removals'],mask['gaps']):
                assert independent_auc(c['X'][a],c['events'],w)-independent_auc(c['X'][j],c['events'],w)==v
    return dict(base,status='ok',details=details,metrics=metrics,methods=methods,curve=curve)
