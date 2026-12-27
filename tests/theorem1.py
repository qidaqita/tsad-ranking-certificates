"""Independent finite checks of the single-file reduction. Standard library only.

No project modules or prior computational results are used.
"""
from bisect import bisect_left
from collections import Counter,defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import accumulate, combinations, product
from pathlib import Path
import datetime as dt
import json, random, sys, time, traceback
if not __debug__: raise ValueError("Run with assertions on.")
SEED=200036
def allsets(n):
    for t in range(1<<n):yield t
def pairs(a,y):
    """Twice the positive-vs-negative wins, measured on raw comparisons."""
    return sum((a[i]>a[j])+(a[i]>=a[j]) for i,u in enumerate(y) if u for j,v in enumerate(y) if not v)
def vec(a,bs,endpts):
    y=[sum(t<=i for t in endpts)%2 for i in range(len(a))]
    assert 0<sum(y)<len(y)
    w=pairs(a,y)
    return tuple(w-pairs(b,y) for b in bs)
def m2(x):
    return [1+sum(v<=u for v in x)+sum(v<u for v in x) for u in x]
def chain(a,bs,nom,dom):
    """Arc weights from left-to-right minima. Omitted states cannot reach the vertex."""
    n=len(a);m=len(nom)//2
    arcs=defaultdict(list)
    for b in bs:
        H=list(accumulate((u-v for u,v in zip(m2(a),m2(b))),initial=0))
        for i in range(m+1):
            ends={nom[2*i-1] if i else -1:0}
            for j in range(i+1,m+1):
                s,e=nom[2*j-2:2*j]
                arcs[i,j].append(min(v for t,v in ends.items() if t<s)+H[e]-H[s])
                left={t:min((v-H[t] for u,v in ends.items() if u<t),default=None) for t in dom[2*j-2]}
                ends={t:min((v+H[t] for u,v in left.items() if u<t and v is not None and
                             (m>1 or u or t<n)),default=None) for t in dom[2*j-1]}
                ends={t:v for t,v in ends.items() if v is not None}
            arcs[i,m+1].append(min(ends.values()))
    paths={0:{(0,)*len(bs):0}}
    for j in range(1,m+2):
        paths[j]={}
        for i in range(j):
            for sums,c in paths[i].items():
                total=tuple(x+y for x,y in zip(sums,arcs[i,j]))
                assert all(abs(v)<=2*n*n for v in total)
                paths[j][total]=min(paths[j].get(total,m+1),c+(j<=m))
    cost=min((c for sums,c in paths[m+1].items() if min(sums)>0),default=None)
    return arcs,cost
def path_tests():
    rng=random.Random(SEED);counts=Counter()
    for n in range(3,10):
        for m in range(1,min((n+1)//2,3)+1):
            legal=[w for w in combinations(range(n+1),2*m) if w!=(0,n)]
            for j in range(12):
                # All choices lie in [0,n], retaining nominal choices after thinning.
                selected=rng.choice(legal)
                dom=[{v for v in range(n+1) if v==u or j%3==0 or rng.randrange(2)} for u in selected]
                ww=[w for w in legal if all(t in d for t,d in zip(w,dom))]
                for rivals in (1,2,3):
                    a=tuple(rng.randrange(4) for t in range(n))
                    bs=[tuple(rng.randrange(4) for t in range(n)) for h in range(rivals)]
                    scores={w:vec(a,bs,w) for w in ww}
                    arcs,got=chain(a,bs,selected,dom)
                    real=None
                    for mask in allsets(m):
                        locks=[i for i in range(m) if mask>>i&1]
                        direct=tuple(map(min,zip(*(s for w,s in scores.items() if
                             all(w[2*i:2*i+2]==selected[2*i:2*i+2] for i in locks)))))
                        route=[0]+[i+1 for i in locks]+[m+1]
                        score=tuple(map(sum,zip(*(arcs[i,j] for i,j in zip(route,route[1:])))))
                        assert score==direct
                        if min(direct)>0:real=min(real if real is not None else m,len(locks))
                        counts['masks']+=1
                    assert got==real
                    counts['cases']+=1
                    counts['direct_vectors']+=len(scores)
                    counts['unique_leader']+=real is not None
                    if real is not None:counts['cost_'+str(real)]+=1
                    counts['full_positive_exclusion']+=m==1 and 0 in dom[0] and n in dom[1]
    return dict(counts)
def graph_tests():
    counts=Counter()
    for v in range(2,5):
        edges=list(combinations(range(v),2))
        n=14*v
        leader=[None]*n
        leader[4],leader[0]=3*v+1,3*v+2
        for i in range(v):
            e=14*i+12
            leader[e-1],leader[e+1]=3*i+3,3*i+1
        unused=iter(sorted(set(range(1,n+1))-set(leader)))
        leader=[next(unused) if t is None else t for t in leader]
        assert sorted(leader)==list(range(1,n+1))
        rivals=[]
        for i,j in edges:
            b=leader[:]
            for h in (i,j):
                e=14*h+12
                b[e-1],b[e+1]=b[e+1],b[e-1]
            b[0],b[4]=b[4],b[0]
            rivals.append(b)
        worst=[0]*(1<<v)
        for choice in product(tuple(product((-1,0,1),repeat=2)),repeat=v):
            eps=[t for i,(x,y) in enumerate(choice) for t in (2+14*i+x,12+14*i+y)]
            values=vec(leader,rivals,eps)
            raw=tuple(2*(-1+2*((choice[i][1]>=0)+(choice[j][1]>=0))) for i,j in edges)
            assert values==raw
            losses=sum(1<<k for k,x in enumerate(values) if x<=0)
            changes=sum(1<<k for k,c in enumerate(choice) if c!=(0,0))
            for locks in allsets(v):
                if not (changes&locks):worst[locks]|=losses
            counts['labelings']+=1
            counts['direct_comparisons']+=len(values)
        for g in range(1,1<<len(edges)):
            for mask in allsets(v):
                covered=all(any(mask>>h&1 for h in edge) for i,edge in enumerate(edges) if g>>i&1)
                assert (g&worst[mask]==0)==covered
                counts['graph_masks']+=1
            counts['graphs']+=1
    return dict(counts)
def swapper(n):
    a,b=[0]*n,[0]*n
    seen=set()
    def place(i,j,l,h):
        assert i!=j and 0<=min(i,j)<=max(i,j)<n and not(a[i] or a[j] or b[i] or b[j])
        assert 0<l<h<=n and not ({l,h}&seen)
        a[i],a[j]=h,l
        b[i],b[j]=l,h
        seen.update((l,h))
    def finish():
        unused=iter(sorted(set(range(1,n+1))-seen,reverse=True))
        for i in range(n):
            if not a[i]:a[i]=b[i]=next(unused)
        assert sorted(a)==sorted(b)==list(range(1,n+1))
        return a,b
    return place,finish
def fast_gap(a,b,windows):
    assert all(i<j for i,j in zip([z for row in windows for z in row],[z for row in windows for z in row][1:]))
    pos={i for l,e in windows for i in range(l,e)}
    n=len(a);p=len(pos)
    def wins(s):
        neg=sorted(s[i] for i in range(n) if i not in pos)
        return sum(bisect_left(neg,s[i]) for i in pos)
    return F(wins(a)-wins(b),p*(n-p))
def path_example():
    labels=[0,1,2]
    edges=[(0,1),(1,2)]
    M=max(labels)+1
    weights=[5*M+x for x in labels]+[9*M-labels[i]-labels[j] for i,j in edges]
    A=sum(weights);T=19*M;s=10*A-T
    N=20*s;n=2*N
    assert (weights,T,n)==([15,16,17,26,24],57,36920)
    spans=[];u=0
    for w in weights:
        c=20*w;l=u+c;e=l+10*c
        spans.append((l,e,c));u=e+c+1
    # Choose permanent support rows from the union of cores and the padded suffix.
    core=iter([t for l,e,c in spans for t in range(l+c,e-c)])
    outer=iter(range(u,n))
    place,finish=swapper(n)
    for i in range(1,s):place(next(core),next(outer),i,i+2*s)
    place(next(core),next(outer),s+1,3*s)
    for i,(l,e,c) in enumerate(spans):
        for h,(x,y) in enumerate(((e-c,e-1),(l-1,l),(next(core),next(outer)),(e,next(outer)))):
            k=4*i+h
            place(x,y,3*s+3*k+1,3*s+3*k+3)
    a,b=finish()
    place,finish=swapper(n)
    for k in range(4):
        for i in range(1,s+1):
            x=k*s+i-1
            out=x if x<2*s else x+20*s
            inn=x+2*s if x<2*s else x+18*s
            place(out,inn,2*k*s+i,(2*k+1)*s+i)
    for i in range(1,s+1):place(4*s+i-1,24*s+i-1,8*s+i,10*s+i)
    c2,d2=finish()
    g2=fast_gap(c2,d2,[(2*s,22*s)])
    assert g2==F(-1,200)
    J=list(accumulate((i-j for i,j in zip(c2,d2)),initial=0))
    count=0;eq=0
    for x in range(4*s+1):
        for y in range(20*s,24*s+1):
            p=y-x
            z=200*(J[y]-J[x])+p*(n-p)
            assert z>=0 and z==200*s*(abs(x-2*s)+abs(y-22*s))-(p-N)**2
            eq+=z==0;count+=1
    assert count==(4*s+1)**2 and eq==1
    H=list(accumulate((i-j for i,j in zip(a,b)),initial=0))
    out=dict(weights=weights,N=N,n=n,T=T,second_endpoint_pairs=count,second_equalities=eq)
    modes={}
    for mode in ('two_sided','right_only'):
        # Calculate every feasible (unnormalized numerator, positive count) from actual permutations.
        # At a fixed count of positives only the smallest numerator affects the minimum.
        choices=[];nt=0
        for l,e,c in spans:
            state={}
            for x in (range(l-c,l+c+1) if mode=='two_sided' else [l]):
                for y in range(e-c,(e+c if mode=='two_sided' else e)+1):
                    delta=H[y]-H[x]-(H[e]-H[l])
                    assert delta==2*((x!=l)+(y!=e-c and y!=e))
                    p=y-x
                    state[p]=min(state.get(p,delta),delta)
                    nt+=1
            choices.append(state)
        rows=[]
        for mask in allsets(len(spans)):
            # Integer bit i means total i positives are attainable at this value of the numerator.
            dp={0:1}
            for k,(l,e,c) in enumerate(spans):
                opt={e-l:0} if mask>>k&1 else choices[k]
                nxt=defaultdict(int)
                for p,d in opt.items():
                    val=H[e]-H[l]+d
                    for prev,bit in dp.items():nxt[val+prev]|=bit<<p
                dp=nxt
            best=None;failing_cells=[]
            for R,bits in sorted(dp.items()):
                lo=(bits&-bits).bit_length()-1
                for p in range(lo,bits.bit_length()):
                    if not bits>>p&1:continue
                    den=p*(n-p)
                    assert den>0 and abs(200*R-den)>=200
                    if 200*R<=den:failing_cells.append((R,p))
                    if best is None or R*best[1]<best[0]*den:best=(R,den)
            assert (bool(failing_cells)==(not(mask&11) or not(mask&22)))
            if failing_cells:assert failing_cells==[(2*s*s-1,N)]
            macro=(F(*best)+g2)/2
            assert abs(macro)>=F(2,n*n)
            rows.append(str(macro))
        assert F(rows[1])==F(-1,681543200)
        assert F(rows[2])==F(1,681543200)
        modes[mode]=dict(first_local_endpoint_pairs=nt,first_lock_masks=len(rows),worst_macro=rows)
    x0=list(map(F,modes['two_sided']['worst_macro']))
    x1=list(map(F,modes['right_only']['worst_macro']))
    assert all(a<=b and a*b>0 for a,b in zip(x0,x1))
    out['strictly_different_masks']=[i for i,(a,b) in enumerate(zip(x0,x1)) if a<b]
    out['modes']=modes
    for mask,cut in [(1,[0,320,340,0,480]),(2,[280,0,340,520,0])]:
        windows=[(l,e-x) for (l,e,c),x in zip(spans,cut,strict=True)]
        observed=(fast_gap(a,b,windows)+g2)/2
        assert observed==F(modes['two_sided']['worst_macro'][mask])
    out['attaining_pair_counts']=2
    return out
def evaluate():
    return dict(paths=path_tests(),variable=graph_tests(),five=path_example())
def h(p):return sha256(Path(p).read_bytes()).hexdigest()
def when():return dt.datetime.now().astimezone().isoformat()
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    result=evaluate()
    assert result==json.loads(Path('tests/theorem1.json').read_bytes())
    print('Verified finite examples for Theorem 1')
