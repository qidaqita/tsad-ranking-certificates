"""Construct the frozen 60-file local tables. Each file is self-contained."""
from pathlib import Path
from fractions import Fraction as Q
import sys,time,datetime,hashlib,traceback,json,itertools
import numpy as np
assert __debug__ and sys.argv[1].isalnum()
sys.path.insert(0,str(Path('src').resolve()))
from boundary import ranks2,prefix,bands
from macro import extremum,ratio
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
now=lambda:datetime.datetime.now().astimezone().isoformat()
read=lambda f:json.loads(Path(f).read_bytes())
out=Path('runs')/sys.argv[1]
out.mkdir()
def save(name,x):
    with (out/name).open('x') as f:json.dump(x,f,default=str,separators=(',',':'))
start=time.monotonic()
m=dict(start=now(),stage='frozen local tables',host='protocol/host.json',budget=900,seed=None,python=sys.version,numpy=np.__version__,
       inputs={p:sha(p) for p in ('runs/Z01/manifest.json','runs/Z02/index.json','runs/Z02/manifest.json','protocol/tsb.md','src/macro.py','src/boundary.py','external/tsb/local.py')},
       command='python -I -B external/tsb/local.py '+out.name,results={})
save('start.json',m)
def file(d):
    z=src['files'][d['id']]
    path=Path('runs/Z01/scores')/z['name']
    assert sha(path)==z['sha']
    x=np.load(path,allow_pickle=False)
    n=d['n']
    r=[ranks2(xs.tolist()) for xs in x.T]+[[n+1]*n]
    iv=[tuple(t) for t in d['events']]
    leaders=sorted({panel[g]['order'][0] for g in ['all',d['group']]})
    cols={a:sorted(set(range(5))-{a}) for a in leaders}
    pairs=sorted(set((a,j) for a in cols for j in cols[a])|
            {(a,5) for a in cols}|{(5,j) for a in cols for j in cols[a]})
    H={(a,b):prefix([i-j for i,j in zip(r[a],r[b])]) for a,b in pairs}
    levels=list(map(Q,d['auc']))+[Q(1,2)]
    assert all(ratio(h,iv)==levels[a]-levels[b] for (a,b),h in H.items())
    result=dict(id=d['id'],cols=cols,pairs=pairs,domains={})
    for pct in (10,20):
        moving=[i for i,u in enumerate(d['settings'][str(pct)]['radius']) if u]
        rows=[]
        for mask in range(1<<len(moving)):
            assert time.monotonic()-start<m['budget']
            locked=[t for i,t in enumerate(moving) if (mask>>i)&1]
            vals={pair:extremum(h,iv,pct,locked) for pair,h in H.items()}
            feasible=bands(n,iv,pct,locked)
            for (a,b),(v,w) in vals.items():
                assert all(l<=i<=h and u<=j<=g for (l,h,u,g),(i,j) in zip(feasible,w))
                assert all(p[1]<q[0] for p,q in zip(w,w[1:])) and all(i<j for i,j in w)
                assert v<=levels[a]-levels[b]
                if len(locked)==len(moving):assert v==levels[a]-levels[b]
                if a!=5 and b!=5:assert v>=vals[a,5][0]+vals[5,b][0]
            rows.append([locked,[[u,w] for u,w in vals.values()]])
            if len(moving)>7 and not mask%256:print(d['id'],pct,mask,round(time.monotonic()-start,1),flush=True)
        result['domains'][pct]=dict(moving=moving,rows=rows)
    return result
try:
    src=read('runs/Z01/manifest.json')
    index=read('runs/Z02/index.json')
    meta=read('runs/Z02/manifest.json')
    assert len(index)==60 and src['status']==meta['status']=='success'
    assert meta['index']==sha('runs/Z02/index.json') and src['inputs']['protocol/tsb.md']==sha('protocol/tsb.md')
    panel=meta['profiles']
    assert not any(v['leader_tie'] for v in panel.values())
    for d in sorted(index,key=lambda z:z['settings']['20']['moving']):
        rec=file(d)
        key=f"{d['id']:02}.json"
        save(key,rec)
        m['results'][key]=sha(out/key)
        with (out/'progress.jsonl').open('a') as f:print(json.dumps([key,m['results'][key],time.monotonic()-start]),file=f)
        if len(m['results'])%10==0:print(len(m['results']),time.monotonic()-start,flush=True)
    m.update(status='success',exit_code=0)
except BaseException:
    m.update(status='failed',exit_code=1,trace=traceback.format_exc());raise
finally:
    m.update(end=now(),seconds=time.monotonic()-start);save('manifest.json',m)
