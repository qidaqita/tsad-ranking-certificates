"""Independent standard-library checker for the 144 NAB costs.
Run in the extracted review directory: python -I -B review/check_proof.py
Optional arguments: source directory, proof.json. No optimizer imports.
"""
import hashlib, json, math, sys
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
GRID=[0,5,10,20,25,50,75,100,125,150,175,200,225,250,275,300,320,350]
NAB=[2,1,5,2,2,2,2,2,1,1,1,3,1,3,1,2,3,2,2,2,2,3,1,3,4]
def need(v):
    if not v:raise ValueError('unsound or malformed evidence')
def nat(i):return type(i) is int and i>=0
def unique(pairs):
    d=dict(pairs);need(len(pairs)==len(d));return d
def load(b):return json.loads(b,object_pairs_hook=unique)

def prepare(group,counts,r):
    # Require a complete Boolean lattice in every file, one rational vector per mask.
    need(len(group)==len(counts))
    tables=[]
    for options,m in zip(group,counts):
        a=[None]*(1<<m)
        for events,values in options:
            need(type(events) is list and all(nat(e) and e<m for e in events))
            need(events==sorted(set(events)) and len(values)==r and all(type(s) is str for s in values))
            mask=sum(2**e for e in events)
            need(a[mask] is None)
            a[mask]=[Q(s) for s in values]
            need(all(abs(x)<=1 for x in a[mask]))
        need(None not in a)
        for mask,v in enumerate(a):
            for i in range(m):
                need(all(x<=y for x,y in zip(v,a[mask|2**i])))
        tables.append(a)
    scale=math.lcm(10000,*(q.denominator for a in tables for v in a for q in v))
    return [[[int(x*scale) for x in v] for v in a] for a in tables],scale

def value(tables,plan,budget,exact=False):
    need(type(plan) is list and len(plan)==len(tables))
    need(all(nat(s) and s<len(a) for s,a in zip(plan,tables)))
    cost=sum(s.bit_count() for s in plan)
    need(cost==budget if exact else cost<=budget)
    return list(map(sum,zip(*(a[s] for s,a in zip(plan,tables)))))

def excludes(tables,allowed,w,budget,target):
    # Exact-cost knapsack. Every state is an attainable integer or absent.
    need(type(w) is list and len(w)==len(tables[0][0]) and all(map(nat,w)) and sum(w)>0)
    reachable={0:0}
    for a,domain in zip(tables,allowed):
        after={}
        for mask in domain:
            gain=sum(x*y for x,y in zip(w,a[mask]))
            for used,old in reachable.items():
                cost=used+mask.bit_count()
                if cost<=budget and (cost not in after or old+gain>after[cost]):
                    after[cost]=old+gain
        reachable=after
    return all(upper<=target*sum(w) for upper in reachable.values())

def tree(node,tables,allowed,budget,target):
    if type(node) is dict:
        need(set(node)=={'w'} and excludes(tables,allowed,node['w'],budget,target))
        return 1
    need(type(node) is list and len(node)==4)
    d,i,left,right=node
    need(nat(d) and d<len(tables) and nat(i) and i<len(tables[d]).bit_length()-1)
    leaves=0
    for bit,child in enumerate((left,right)):
        a=allowed.copy()
        a[d]=[s for s in allowed[d] if (s>>i)&1==bit]
        need(len(a[d])>0)
        leaves+=tree(child,tables,a,budget,target)
    return leaves

def claim(tables,scale,t,k,item):
    need(nat(t) and nat(item['t']) and item['t']==t)
    need(item['k']==k and (k is None or (nat(k) and nat(item['k']))))
    target=(scale//10000)*len(tables)*t
    keys={'t','k','plan'}
    if k is None:
        need(set(item)==keys and item['plan'] is None)
        full=[len(a)-1 for a in tables]
        need(min(value(tables,full,sum(full)))<=target)
        return 'infeasible',0
    need(min(value(tables,item['plan'],k,True))>target)
    if k==0:
        need(set(item)==keys)
        return 'zero',0
    keys.add('lower')
    domain=[range(len(a)) for a in tables]
    leaves=tree(item['lower'],tables,domain,k-1,target)
    r=len(tables[0][0])
    if leaves==1:
        need(set(item)==keys)
        if max(item['lower']['w'])==sum(item['lower']['w']):return 'single',1
        for j in range(r):
            need(not excludes(tables,domain,[int(j==h) for h in range(r)],k-1,target))
        return 'weighted',1
    # A distribution with all expected coordinates above target defeats every root weight.
    need(set(item)==keys|{'obstruction'})
    total=[0]*r
    for mult,s in item['obstruction']:
        need(nat(mult) and mult>0)
        for j,v in enumerate(value(tables,s,k-1)):total[j]+=mult*(v-target)
    need(min(total)>0)
    return 'split',leaves

def verify(folder,proof):
    f={name:(folder/name).read_bytes() for name in ['panels.json','runs/D05/raw.jsonl']}
    need(set(proof)=={'sha256','cases'} and proof['sha256']=={n:hashlib.sha256(b).hexdigest() for n,b in f.items()})
    panels=load(f['panels.json'])
    source={}
    for a in map(load,f['runs/D05/raw.jsonl'].splitlines()):
        need(type(a['trim']) is bool and type(a['pct']) is int)
        name=f"NAB-{int(a['trim'])}-{a['pct']}"
        need(name not in source)
        source[name]=[q['table'] for q in a['files']]
    need(set(source)=={f'NAB-{t}-{p}' for t in (0,1) for p in (5,10,20,40)})
    need(set(source)==set(panels)==set(proof['cases']))
    counts=Counter()
    for name,item in panels.items():
        tables,h=prepare(source[name],NAB,5)
        curve=item
        need([a[0] for a in curve]==GRID)
        for (t,k),record in zip(curve,proof['cases'][name],strict=True):
            try:kind,leaves=claim(tables,h,t,k,record)
            except Exception as e:raise ValueError((name,t,k)) from e
            counts[kind]+=1
            counts['cases']+=1
            counts['leaves']+=leaves
            if kind=='split':print(name,t,k,'obstruction verified, leaves',leaves)
    need(counts['cases']==144)
    return dict(counts)

if __name__=='__main__':
    folder=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]
    file=Path(sys.argv[2]) if len(sys.argv)>2 else folder/'proof.json'
    print('Conditional on the supplied local tables:',verify(folder,load(file.read_bytes())))
