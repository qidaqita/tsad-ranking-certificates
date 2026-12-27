"""Post-hoc label-domain sensitivity for the eight NAB settings.
The relaxed model keeps the core and envelope, with zero radius for a lock.
A point in the envelope outside the union of the cores may vary freely.
Both methods still use the same labels for a paired comparison.
Python 3.12+, standard library only. From an unmodified extraction run
    python -I -S -B review/nab_domains.py NEW_DIRECTORY
"""
import sys, json, csv
from pathlib import Path
from fractions import Fraction as Q
from itertools import accumulate
from collections import Counter
from math import lcm
from hashlib import sha256
if not __debug__: raise RuntimeError('Assertions must be enabled')
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'review'))
from check_spacings import local, prep
from check_proof import prepare, value, tree
def ranks(v):
    h=Counter(v)
    d={}; n=0
    for x in sorted(h):
        d[x]=2*n+1+h[x]
        n+=h[x]
    return [d[x] for x in v]

def free_min(w,mandatory,optional):
    # For a given positive count, the cheapest additional positive rows are
    # those with the smallest doubled midrank contrasts.
    s=sum(w[i] for i in mandatory)
    z=sorted(w[t] for t in optional)
    return min(Q(num,2*p*(len(w)-p)) for p,num in
               enumerate(accumulate(z,initial=s),len(mandatory)) if 0<p<len(w))

def masks(file,order,models,trim,pct):
    cut=min(file['n']*15//100,750) if trim else 0
    n=file['n']-cut
    vs=[ranks(file['ranks'][models.index(m)][cut:]) for m in order]
    weights=[[x-y for x,y in zip(vs[0],v)] for v in vs[1:]]
    iv=[(s-cut,e-cut) for s,e in file['iv']]
    out={}
    for mask in range(1<<len(iv)):
        core=set(); band=set()
        locked=tuple(i for i in range(len(iv)) if mask & (1<<i))
        for i,(s,e) in enumerate(iv):
            k=0 if i in locked else (e-s)*pct//100
            assert 0<=s<=s+k<e-k<=e<=n
            core.update(range(s+k,e-k))
            band.update(range(max(0,s-k),min(n,e+k)))
        out[locked]=tuple(free_min(w,core,band-core) for w in weights)
    return out

def vector(tables,plan):
    cols=zip(*(tab[tuple(chosen)] for tab,chosen in zip(tables,plan,strict=True)))
    return [sum(v)/len(tables) for v in cols]

def search(tables):
    """Exclude cheaper budgets via per-column exact cardinality knapsack bounds.
    No call to the manuscript's optimizer. No row dominance assumptions.
    """
    r=len(tables[0][()])
    zero=(0,)*r
    scales=[lcm(*(v[j].denominator for t in tables for v in t.values())) for j in range(r)]
    def scale(v):return tuple(int(a*b) for a,b in zip(scales,v))
    def plus(a,b):return tuple(x+y for x,y in zip(a,b))
    # Use a different sorting rule than the manuscript algorithm.
    idx=sorted(range(len(tables)),key=lambda i:-sum(max(v[j] for v in tables[i].values())-tables[i][()][j] for j in range(r)))
    rows=[[(m,scale(v)) for m,v in tables[i].items()] for i in idx]
    max_b=sum(max(len(m) for m in t) for t in tables)
    dp={len(rows):[zero]*(max_b+1)}
    for i in range(len(rows)-1,-1,-1):
        dp[i]=[]
        for b in range(max_b+1):
            poss=[plus(v,dp[i+1][b-len(m)]) for m,v in rows[i] if len(m)<=b]
            dp[i].append(tuple(map(max,zip(*poss))))
    calls=0
    def visit(i,b,z):
        nonlocal calls
        calls+=1
        if min(plus(z,dp[i][b]))<=0:return None
        if i==len(rows):return []
        for m,v in rows[i]:
            if len(m)>b:continue
            ans=visit(i+1,b-len(m),plus(z,v))
            if ans is not None:return [m]+ans
        return None
    initial=next(b for b,z in enumerate(dp[0]) if min(z)>0)
    for b in range(initial,max_b+1):
        plan=visit(0,b,zero)
        if plan is not None:
            plan=[m for _,m in sorted(zip(idx,plan))]
            g=min(vector(tables,plan))
            assert sum(map(len,plan))==b and g>0
            return dict(cost=b,initial_bound=initial,calls=calls,plan=plan,gap=str(g))
    raise ValueError('no feasible plan')


def scalar(tab,allowed,w,b):
    """At-most-b upper bound for a rival mixture, and a maximizing plan."""
    best={0:(0,())}
    for t,masks in zip(tab,allowed,strict=True):
        tmp={}
        for m in masks:
            terms=sum(a*c for a,c in zip(t[m],w))
            for used,(z,path) in best.items():
                k=used+m.bit_count()
                if k>b:continue
                if k not in tmp or z+terms>tmp[k][0]:
                    tmp[k]=(z+terms,path+(m,))
        best=tmp
    return max(best.values(),default=(None,()))

def prove(tab,allowed,b,depth=0):
    """Try pure columns and short rational mixtures, then split on a bit."""
    r=len(tab[0][0])
    active=[]; plans=[]
    for j in range(r):
        w=[int(i==j) for i in range(r)]
        z,m=scalar(tab,allowed,w,b)
        if z is None or z<=0:return {'w':w}
        if sum(min(t[mask][j] for mask in group) for t,group in zip(tab,allowed))<=0:
            active.append(j);plans.append(m)
    for i,j in [(x,y) for x in active for y in active if x<y]:
        for a,c in ((1,1),(1,2),(2,1),(1,3),(3,1),(2,3),(3,2),(1,4),(4,1)):
            w=[a if k==i else c if k==j else 0 for k in range(r)]
            z,m=scalar(tab,allowed,w,b)
            if z<=0:return {'w':w}
    choices=[]
    for d,maskset in enumerate(allowed):
        for bit in range(len(tab[d]).bit_length()-1):
            if len({(m>>bit)&1 for m in maskset})<2:continue
            split=len({(m[d]>>bit)&1 for m in plans})
            spread=max((abs(t[mask][j]-t[mask^(1<<bit)][j]) for t in (tab[d],)
                        for mask in maskset for j in active),default=0)
            choices.append((split,spread,d,bit))
    if not choices:raise ValueError("No separating branch")
    _,_,d,bit=max(choices)
    node=[d,bit]
    for sign in (0,1):
        child=allowed.copy()
        child[d]=[m for m in allowed[d] if (m>>bit)&1==sign]
        node.append(prove(tab,child,b,depth+1))
    return node

def certify(tables):
    p=search(tables)
    b=p['cost']
    encoded=[[[list(k),list(map(str,v))] for k,v in t.items()] for t in tables]
    tab,scale=prepare(encoded,[len(t).bit_length()-1 for t in tables],5)
    plan=[sum(1<<k for k in keys) for keys in p['plan']]
    p['gap_by_rival']=[str(Q(v,len(tab)*scale)) for v in value(tab,plan,b,True)]
    assert min(map(Q,p['gap_by_rival']))==Q(p['gap'])>0
    if b:
        all_masks=[range(len(t)) for t in tab]
        cert=prove(tab,all_masks,b-1)
        p['leaves']=tree(cert,tab,all_masks,b-1,0)
        p['lower']=cert
        if p['leaves']==1:
            w=cert['w']
            z,_=scalar(tab,all_masks,w,b-1)
            p['upper_cheaper']=str(Q(z,len(tab)*scale*sum(w)))
    return p

def interval_tables(records,order,pct):
    tabs=[]
    for n,iv,H in records:
        t={}
        baseline=[(n+1)*i for i in range(n+1)]
        low=local([x-y for x,y in zip(H[order[0]],baseline)],iv,pct)
        cols=[local([x-y for x,y in zip(baseline,H[c])],iv,pct) for c in order[1:]]
        for m in range(1<<len(iv)):
            mask=tuple(i for i in range(len(iv)) if m&(1<<i))
            lo=low(mask)
            t[mask]=tuple(lo+f(mask) for f in cols)
        tabs.append(t)
    return tabs

def main():
    if len(sys.argv)!=2:raise SystemExit('Supply a new output directory')
    out=Path(sys.argv[1]);out.mkdir(parents=True)
    paths=[root/'runs/H01/ranks.json',root/'runs/D05/raw.jsonl']
    source=json.loads(paths[0].read_bytes())
    docs=list(map(json.loads,paths[1].read_bytes().splitlines()))
    assert len(docs)==8
    result={'sources':{f.name:sha256(f.read_bytes()).hexdigest() for f in paths},'panels':{}}
    summary=[]
    for trim in [True,False]:
        records,order,ave=prep(source,trim)
        for pct in (5,10,20,40):
            panel,=[d for d in docs if d['trim']==trim and d['pct']==pct]
            assert panel['order']==order
            tag=('trimmed' if trim else 'all')+str(pct)
            ordered=[{tuple(m):tuple(map(Q,v)) for m,v in f['table']} for f in panel['files']]
            free=[masks(f,order,source['models'],trim,pct) for f in source['files']]
            sep=interval_tables(records,order,pct)
            assert sum(map(len,free))==146
            for o,a,i in zip(ordered,free,sep,strict=True):
                assert o.keys()==i.keys()==a.keys()
                for key in o:
                    assert all(x>=y and x>=z for x,y,z in zip(o[key],a[key],i[key]))
                full=max(o,key=len)
                assert o[full]==a[full]==i[full]
            assert vector(free,[()]*25)==list(map(Q,panel['free']))
            p={'detectors':order}
            for name,tab in [('ordered',ordered),('free',free),('interval',sep)]:
                q=certify(tab)
                q['unlocked']=str(min(vector(tab,[()]*len(tab))))
                q['at_original']=str(min(vector(tab,panel['cert']['locks'])))
                q['table_digest']=sha256(json.dumps([[[k,list(map(str,t[k]))] for k in sorted(t)] for t in tab],separators=(',',':')).encode()).hexdigest()
                p[name]=q
                fmt=lambda x:format(float(Q(x)),'.12f')
                summary.append([tag,name,fmt(q['unlocked']),q['cost'],fmt(q['gap']),fmt(q['at_original']),
                                q.get('leaves',0),fmt(q['upper_cheaper']) if 'upper_cheaper' in q else ''])
                print(*summary[-1],flush=True)
            assert p['ordered']['cost']==panel['cert']['k']<=min(p['free']['cost'],p['interval']['cost'])
            result['panels'][tag]=p
    (out/'nab_domains.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8',newline='\n')
    with (out/'nab_domains.csv').open('x',encoding='utf-8',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['setting','criterion','zero_lead','cost','witness_lead','lead_at_first_ordered','leaves','single_leaf_cheaper_upper'])
        w.writerows(summary)
if __name__=='__main__':main()
