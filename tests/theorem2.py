"""Finite checks of Theorem 2, Corollary 1 and the conservative discretization.
Neither prior experiment code nor mathematical solver libraries are imported.
"""
from collections import Counter
from datetime import datetime
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import prod
from pathlib import Path
from random import Random
import json, sys, time, traceback

if not __debug__:
    raise RuntimeError("Assertions required")
SEED = 153205
P9 = (7,11,13,17,19,23,29,31,37)
stats = Counter()

def windows(w, n):
    if w==5:
        return [(2,7)]+[(a,b) for a,b in product((1,2,3),(6,7,8)) if (a,b)!=(2,7)]
    assert w==10
    return [(n-10,n),(n-11,n)]

def score(x,l,u):
    # Count concordant positive/negative pairs literally, independently of rank sums.
    negatives = x[:l]+x[u:]
    wins = sum(s>t for s in x[l:u] for t in negatives)
    stats["direct_aucs"]+=1
    return F(wins,len(negatives)*(u-l))

def rows(cols,w):
    n=len(cols[0])
    assert n>=12 and all(sorted(x)==list(range(1,n+1)) for x in cols)
    stats["permutations_checked"]+=len(cols)
    res=[]
    for l,u in windows(w,n):
        y=[score(x,l,u) for x in cols]
        res.append(tuple(y[0]-v for v in y[1:]))
    return res

def constant(w,p,c,sign,axis):
    n=p+w
    if w==5:
        plus,minus=([1,3,7],[0,8,9]) if sign==1 else ([3,0],[2,6])
    else:
        plus,minus=([p-1,p],[0,1]) if sign==1 else ([p-1],[p])
    lo={1:[1,3,5],2:[1,2,5]}.get(c,[1,2,3])
    leader=[0]*n
    for j,(i,k) in enumerate(zip(plus,minus,strict=True)):
        leader[i]=lo[j]+c
        leader[k]=lo[j]
    remain=iter(sorted(set(range(1,n+1))-set(leader),reverse=True))
    leader=[x or next(remain) for x in leader]
    rival=leader.copy()
    for i,k in zip(plus,minus,strict=True):
        rival[i],rival[k]=rival[k],rival[i]
    cols=[leader,leader,leader]
    cols[1+axis]=rival
    z=rows(cols,w)
    assert all(t[1-axis]==0 for t in z)
    assert z[0][axis]==min(t[axis] for t in z)==F(sign*c,w*p)
    stats["constant_files_checked"]+=1
    return z[0]

def triple_file(w,ids):
    ps=[P9[i] for i in ids]
    d=prod(ps)
    t=sum(d//p for p in ps)
    n=w+d
    if w==5:
        pivot,others,assign=2,[0,n-1],[n,n-t,n-(d-t)]
    else:
        pivot,others,assign=d-1,[d,d+1],[1,1+t,1+d-t]
    x=[0]*n
    for i,u in zip([pivot]+others,assign,strict=True):
        x[i]=u
    left=iter(sorted(set(range(1,n+1))-set(x)))
    x=[a or next(left) for a in x]
    cols=[x]
    for i in others:
        rival=x.copy()
        rival[pivot],rival[i]=rival[i],rival[pivot]
        cols.append(rival)
    z=rows(cols,w)
    assert z[0]==(F(t,w*d),F(d-t,w*d))
    assert tuple(map(min,zip(*z)))==(0,0)
    assert (0,0) in z
    stats["triple_files_checked"]+=1
    return z[0]

def check_balances(q, w, constants):
    ps=P9[:3*q]
    P=prod(ps)
    # Only the displayed fixed tiny primes are used. Check each residue by exhaustion.
    cs=[next(c for c in range(1,p) if c*(P//p)%p==1) for p in ps]
    h,rem=divmod(sum(c*(P//p) for c,p in zip(cs,ps,strict=True)),P)
    assert rem==1 and 0<=h<3*q
    files=[]
    for p,c in zip(ps,cs,strict=True):
        if c>1:
            files.append(constants[w,p,c-1,1,0])
        files.append(constants[w,p,c+1,1,1])
    files.extend([constants[w,7,7,-1,0]]*h)
    files.extend([constants[w,7,7,-1,1]]*(q+h))
    gap=tuple(map(sum,zip(*files)))
    T=sum(F(1,p) for p in ps)
    assert gap==((-T+F(1,P))/w,(-q+T+F(1,P))/w)
    return P,len(files),gap

def check_reductions(q, w, constants):
    P,nfixed,base=check_balances(q,w,constants)
    universe=set(range(3*q))
    if q==1:
        options=[(0,1,2)]
        families=[(0,)]
    elif q==2:
        options=list(combinations(range(6),3))
        families=(f for m in range(2,7) for f in combinations(range(20),m)
                  if set().union(*(options[i] for i in f))==universe)
    else:
        # One positive and one negative full-cover instance on nine elements.
        options=[(0,1,2),(3,4,5),(6,7,8),(0,3,6),(0,4,7),(0,5,8)]
        families=[(0,1,2,3,4,5),(0,3,4,5)]
    t=[triple_file(w,s) for s in options]
    outcomes={}
    for k in range(q+1):
        for locked in combinations(range(len(t)),k):
            v=tuple(base[j]+sum(t[i][j] for i in locked) for j in (0,1))
            assert sum(v)==F(k-q,w)+F(2,w*P)
            # Decide exact cover directly from element multiplicities.
            ok=Counter(x for i in locked for x in options[i])==Counter(universe)
            assert (min(v)>0)==ok
            if ok:assert v==(F(1,w*P),F(1,w*P))
            if min(v)==0:stats["strict_tie_controls"]+=1
            outcomes[locked]=v
    y=no=checks=0
    for f in families:
        assert len(f)<min(P9) and set().union(*(options[i] for i in f))==universe
        assert min(base[j]+sum(t[i][j] for i in f) for j in (0,1))>0
        D=len(f)+nfixed
        scale=200//w
        s=(D+scale-3)//(scale-2)
        assert (scale-2)*(s-1)<D<=(scale-2)*s
        pad=tuple(s*sum(c[j] for c in (constants[w,7,7,1,0],constants[w,7,7,1,1]))
                  for j in (0,1))
        assert pad==(F(scale*s,200),)*2
        # Exact check of the affine padding for every possible original gap.
        # Both shifted numerators have additive constant zero, denominator positive.
        assert all(200*x-scale*s==0 for x in pad) and scale*s>0
        passed=False
        for k in range(q+1):
            for a in combinations(f,k):
                passed|=min(outcomes[a])>0
                checks+=1
        y+=passed
        no+=not passed
    if q>1:assert y>0 and no>0
    return {"cover":y,"no_cover":no,"tested_subsets":checks,"P":P,"fixed_files":nfixed}

def best(table,b):
    return max(min(v) for v,c in table if c<=b)

def dynamic(files,scale):
    r=len(files[0][0])
    states={(0,)*r:0}
    for choices in files:
        nxt={}
        for row,cost in states.items():
            for price,action in enumerate(choices):
                key=tuple(u+int((scale*v)//1) for u,v in zip(row,action,strict=True))
                nxt[key]=min(nxt.get(key,len(files)+1),cost+price)
        states=nxt
    return [F(best(states.items(),b),scale*len(files)) for b in range(len(files)+1)]

def local_checks():
    rng=Random(SEED)
    discr=Counter()
    for w in (5,10):
        for r in (1,2,3):
            for trial in range(20):
                D=1+trial%7
                lengths=[w+rng.choice([7,8]) for _ in range(D)]
                files=[]
                for n in lengths:
                    cols=[rng.sample(range(1,n+1),n) for _ in range(r+1)]
                    v=rows(cols,w)
                    files.append((tuple(map(min,zip(*v))),v[0]))
                allrows=[]
                for actions in product((0,1),repeat=D):
                    sums=[sum(z)/D for z in zip(*(files[i][j] for i,j in enumerate(actions)))]
                    allrows.append((sums,sum(actions)))
                exact=[best(allrows,b) for b in range(D+1)]
                Q=prod(2*p*(n-p) for n in set(lengths) for p in range(w-2,w+3)) if w==5 else prod(
                    2*p*(n-p) for n in set(lengths) for p in (10,11))
                assert all((v*Q).denominator==1 for x in files for y in x for v in y)
                assert dynamic(files,Q)==exact
                stats["scaled_budget_checks"]+=len(exact)
                if r==1:
                    gain=sorted([b[0]-a[0] for a,b in files],reverse=True)
                    start=sum(a[0] for a,_ in files)
                    assert [(start+sum(gain[:b]))/D for b in range(D+1)]==exact
                    stats["sorting_budget_checks"]+=len(exact)
                for M in (1,2,3,7,31,100,1000):
                    for a,b in zip(dynamic(files,M),exact,strict=True):
                        assert a<=b<a+F(1,M)
                        for delta in (0,F(1,200)):
                            if a>delta:
                                assert b>delta
                                discr["confirmed"]+=1
                            elif a+F(1,M)<=delta:
                                assert b<=delta
                                discr["rejected"]+=1
                                if a+F(1,M)==delta:discr["endpoint_rejections"]+=1
                            else:discr["unknown"]+=1
    assert all(discr[k] for k in ("confirmed","rejected","unknown","endpoint_rejections"))
    return dict(discr)

def run():
    constants={(w,p,c,s,a):constant(w,p,c,s,a)
               for w in (5,10) for p in range(7,38) for c in range(1,p+1)
               for s in (1,-1) for a in (0,1)}
    reductions={f"q{q}_w{w}":check_reductions(q,w,constants) for q in (1,2,3) for w in (5,10)}
    rounding=local_checks()
    return dict(reductions=reductions,rounding=rounding,counts=dict(stats))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    result=run()
    assert result==json.loads(Path('tests/theorem2.json').read_bytes())
    print('Verified finite examples for Theorem 2')
