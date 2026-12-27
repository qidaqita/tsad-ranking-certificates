"""Compare all three fixed panels and both radii, including failed proxy plans."""
import hashlib,json,time,sys,traceback
from datetime import datetime
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
assert __debug__ and sys.argv[1].isalnum()
sys.path.insert(0,str(Path('src').resolve()))
from macro import certificate
from tails import additive
out=Path('runs')/sys.argv[1]
out.mkdir()

now=lambda:datetime.now().astimezone().isoformat()
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
read=lambda p:json.loads(Path(p).read_bytes())
start=time.monotonic()
def save(p,t):
    with (out/p).open('x',encoding='utf8') as f:json.dump(t,f,default=str,ensure_ascii=False)
def score(t,s):
    return min(map(sum,zip(*(m[tuple(u)] for m,u in zip(t,s,strict=True)))))/len(t)
def greedy(t):
    conf=[() for _ in t]
    sc=[score(t,conf)]
    steps=[]
    allfree=[(d,i) for d,a in enumerate(t) for i in sorted(max(a,key=len))]
    base=list(map(sum,zip(*(a[()] for a in t))))
    while allfree:
        def gain(d,i):
            prev=conf[d]
            take=tuple(sorted(prev+(i,)))
            return [z+x-y for z,x,y in zip(base,t[d][take],t[d][prev])]
        d,i=max(allfree,key=lambda u:min(gain(*u)))
        allfree.remove((d,i))
        base=gain(d,i)
        conf[d]=tuple(sorted(conf[d]+(i,)))
        sc.append(min(base)/len(t))
        assert sc[-1]>=sc[-2] and score(t,conf)==sc[-1]
        steps.append((d,i))
    return sc,steps

ins=['runs/Z02/index.json','runs/Z02/manifest.json','runs/Z03/manifest.json','protocol/tsb.md','src/macro.py','src/tails.py','external/tsb/compare.py']
md=dict(start=now(),id=out.name,stage='predefined TSB-AD comparison',command='python -I -B '+' '.join(sys.argv),seed=None,budget=900,host='protocol/host.json',python=sys.version,numpy=np.__version__,inputs={p:sha(p) for p in ins})
save('start.json',md)
def calc(g,p):
    order=profiles[g]['order']
    a,*r=order
    ids=[];moving=[];shared=[];separate=[]
    for d in index:
        if g not in ('all',d['group']):continue
        i=d['id']
        z=files[i]
        u=z['domains'][p]
        ids.append(i);moving.append(u['moving'])
        s={};t={}
        for locks,vals in u['rows']:
            row={tuple(pair):Q(rec[0]) for pair,rec in zip(z['pairs'],vals,strict=True)}
            k=tuple(moving[-1].index(v) for v in locks)
            s[k]=tuple(row[a,j] for j in r)
            t[k]=tuple(row[a,5]+row[5,j] for j in r)
            assert all(x>=y for x,y in zip(s[k],t[k]))
        full=tuple(range(len(moving[-1])))
        assert s[full]==t[full]==tuple(Q(d['auc'][a])-Q(d['auc'][j]) for j in r)
        assert len(s)==1<<len(full)
        shared.append(s);separate.append(t)
    path,steps=greedy(shared)
    def gaps(t):
        return [sum(c)/len(t) for c in zip(*(m[()] for m in t))]
    print(g,p,'empty',[[round(float(v),6) for v in gaps(t)] for t in [shared,separate]],flush=True)
    tests=[]
    for typ,table in [('shared',shared),('interval',separate),('additive',list(map(additive,shared)))]:
        for h in [0,50,100]:
            delta=Q(h,10000)
            tick=time.monotonic()
            assert tick-start<900
            try:
                z=certificate(table,delta,maxnodes=1000000)
                if z['k'] is not None:
                    plan=z['locks']
                    z.update(predicted=score(table,plan),actual=score(shared,plan))
                    assert sum(map(len,plan))==z['k'] and z['predicted']>delta
                    if typ!='additive':assert z['actual']>delta
                z['status']='solved'
            except RuntimeError as e:z=dict(status='unresolved',error=str(e))
            if typ=='shared' and z['status']=='solved':
                k=next((j for j,b in enumerate(path) if b>delta),None)
                z['greedy_k']=k
                assert k==z['k'] or k>z['k']
            z.update(h=h,typ=typ,elapsed=time.monotonic()-tick)
            print(typ,h,z.get('k'),z.get('greedy_k'),z.get('status'),round(float(z.get('actual',0)),7),flush=True)
            tests.append(z)
    return dict(order=order,ids=ids,moving=moving,path=path,steps=steps,shared=gaps(shared),interval=gaps(separate),tests=tests)
try:
    index=read(ins[0]);profiles=read(ins[1])['profiles'];manifest=read(ins[2])
    assert manifest['status']=='success' and manifest['inputs'][ins[0]]==sha(ins[0])
    files={}
    for k,dig in manifest['results'].items():
        f=Path('runs/Z03')/k
        assert sha(f)==dig
        z=read(f);files[z['id']]=z
    assert len(files)==60
    for g in ('all','SMD','OPPORTUNITY'):
        for p in ('10','20'):save(g+'-'+p+'.json',calc(g,p))
    md.update(status='success',exit_code=0,outputs={p.name:sha(p) for p in out.glob('*.json') if p.name!='start.json'})
except BaseException:
    md.update(status='failed',trace=traceback.format_exc(),exit_code=1);raise
finally:
    md.update(end=now(),seconds=time.monotonic()-start)
    save('manifest.json',md)
