"""Open released labels only after all scores are sealed and verified."""
from pathlib import Path
import sys,json,time,datetime,hashlib,zipfile,csv,io,traceback,collections
from fractions import Fraction as Q
import numpy as np
assert __debug__ and len(sys.argv)==2 and sys.argv[1].isalnum()
out=Path('runs')/sys.argv[1];out.mkdir()
src=Path('runs/Z01')
read=lambda f:json.loads(Path(f).read_bytes())
now=lambda:datetime.datetime.now().astimezone().isoformat()
sha=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest()
def save(k,t):
    with (out/k).open('x') as f:json.dump(t,f,default=str,indent=1)
start=time.monotonic()
m=dict(stage='frozen eligibility, primary ranking and domain inventory',start=now(),python=sys.version,numpy=np.__version__,budget=900,host='protocol/host.json',
       seed=None,command='python -I -B external/tsb/inventory.py '+out.name,inputs={p:sha(p) for p in ('runs/Z01/manifest.json','external/tsb/inventory.py','protocol/tsb.md')})
save('start.json',m)
def auc(x,y):
    neg=np.sort(x[y==0])
    pos=x[y==1]
    return Q(int(np.sum(np.searchsorted(neg,pos,'left')+np.searchsorted(neg,pos,'right'))),2*len(neg)*len(pos))
try:
    g=read(src/'manifest.json')
    assert g['status']=='success' and len(g['files'])==60
    for p,h in g['inputs'].items():assert sha(p)==h
    for d in g['files']:assert sha(src/'scores'/d['name'])==d['sha']
    index=[];excluded=[]
    with zipfile.ZipFile('external/tsb/TSB-AD-U.zip') as zf:
        for i,d in enumerate(g['files']):
            with zf.open('TSB-AD-U/'+d['file']) as fp:
                data=np.loadtxt(fp,delimiter=',',skiprows=1)
            assert data.shape==(d['n'],2) and hashlib.sha256(data[:,0].tobytes()).hexdigest()==d['series']
            assert np.isin(data[:,1],[0,1]).all()
            y=data[:,1].astype('int8')
            if y.max()==y.min():excluded.append((i,int(y[0])));continue
            ends=np.flatnonzero(np.diff(np.r_[0,y,0])).reshape((-1,2)).tolist()
            sc=np.load(src/'scores'/d['name'],allow_pickle=False)
            settings={}
            for pct in (10,20):
                r=[(b-a)*pct//100 for a,b in ends]
                settings[pct]=dict(moving=sum(z>0 for z in r),radius=r,total=sum(r),maximum=max(r))
            index.append(dict(id=i,group=d['file'].split('_')[1],source=d['file'],series=d['series'],labels=hashlib.sha256(y.tobytes()).hexdigest(),
                n=len(y),p=int(y.sum()),events=ends,auc=[auc(x,y) for x in sc.T],settings=settings))
    m['profiles']={}
    for name,subset in [('all',index)]+[(group,[d for d in index if d['group']==group]) for group in ('SMD','OPPORTUNITY')]:
        means=[sum(c)/len(subset) for c in zip(*(d['auc'] for d in subset))]
        order=sorted(range(5),key=lambda i:-means[i])
        info=dict(files=len(subset),unique_data=len({d['series'] for d in subset}),unique_labels=len({d['labels'] for d in subset}),
                  n=sum(d['n'] for d in subset),p=sum(d['p'] for d in subset),events=sum(len(d['events']) for d in subset),
                  auc=means,order=order,leader_tie=means[order[0]]==means[order[1]],
                  multi=sum(len(d['events'])>1 for d in subset),domains={})
        for pct in (10,20):
            settings=[d['settings'][pct] for d in subset]
            info['domains'][pct]=dict(active=sum(u['moving'] for u in settings),histogram=collections.Counter(u['moving'] for u in settings),
                max_total=max(u['total'] for u in settings),max_radius=max(u['maximum'] for u in settings),masks=sum(1<<u['moving'] for u in settings))
        m['profiles'][name]=info
        print(name,{k:v for k,v in info.items() if k!='auc'},[round(float(v),6) for v in means])
    save('index.json',index)
    m.update(status='success',exit_code=0,excluded=excluded,index=sha(out/'index.json'))
except BaseException:
    m.update(status='failed',exit_code=1,trace=traceback.format_exc());raise
finally:
    m.update(end=now(),elapsed=time.monotonic()-start);save('manifest.json',m)
