"""Direct pair counts from review/x3c_adversarial.md. No project imports."""
assert __debug__
from itertools import combinations as comb
from fractions import Fraction as Q
from math import prod
from collections import Counter

def delta(a,b):
    return [Q(sum((a[i]>a[j])-(b[i]>b[j])
                  for i in range(s,t)
                  for j in (*range(s), *range(t,len(a)))),
              (t-s)*(len(a)-t+s)) for s in [1,2,3] for t in [6,7,8]]

def test_constant(p,c,sgn):
    pairs = {1:[(1,2),(3,4),(5,6)],2:[(1,3),(2,4),(5,7)]}.get(
             c, [(i,i+c) for i in (1,2,3)])
    positions = [(1,0),(3,8),(7,9)] if sgn==1 else [(3,2),(0,6)]
    a,b = [0]*(p+5),[0]*(p+5)
    for (lo,hi),(u,v) in zip(pairs,positions):
        a[u],a[v],b[u],b[v] = hi,lo,lo,hi
    for i,k in zip([i for i,x in enumerate(a) if x==0],
                   sorted(set(range(1,len(a)+1))-set(a)),strict=True):
        a[i]=b[i]=k
    assert sorted(a)==sorted(b)==list(range(1,p+6))
    d=delta(a,b)
    assert min(d)==d[4]==Q(sgn*c,5*p)
for p in range(7,44):
    for c in range(1,p+1):
        for sgn in (-1,1): test_constant(p,c,sgn)

ps=(7,11,13,17,19,23)
P=prod(ps)
triples=list(comb(range(6),3))
for r in triples:
    D=prod(ps[i] for i in r)
    t=sum(D//ps[i] for i in r)
    n=D+5
    a=list(range(1,n+1))
    for i,v in ((2,n),(0,n-t),(n-1,n-D+t)):
        j=a.index(v)
        a[i],a[j]=a[j],a[i]
    for k,u in ((0,t),(n-1,D-t)):
        b=a.copy()
        b[2],b[k]=b[k],b[2]
        d=delta(a,b)
        assert min(d)==0 and d[4]==Q(u,5*D)
cs=[pow(P//p,-1,p) for p in ps]
h,rem=divmod(sum(c*(P//p) for c,p in zip(cs,ps)),P)
assert rem==1
T=sum(P//p for p in ps)
A=sum((c-1)*(P//p) for c,p in zip(cs,ps))-h*P
B=sum((c+1)*(P//p) for c,p in zip(cs,ps))-(h+2)*P
assert A==1-T and B==1+T-2*P
cnt=Counter()
for m in range(2,6):
    for family in comb(triples,m):
        if len(set().union(*map(set,family)))!=6: continue
        cnt['families']+=1
        found=False
        for k in range(3):
            for subset in comb(family,k):
                W=sum(P//ps[i] for s in subset for i in s)
                exact=(k==2 and len(set().union(*map(set,subset)))==6)
                assert exact==(W+A>0 and k*P-W+B>0)
                found |= exact
                cnt['subsets']+=1
        cnt['yes' if found else 'no']+=1
print('constants',sum(2*p for p in range(7,44)),'triples',len(triples))
print('P',P,'cs',cs,'h',h,'counts',cnt)
