"""Pack de-identified per-mask minima and map solver indices to original event IDs."""
import sys,time,hashlib,csv,json,datetime,traceback
from pathlib import Path
assert __debug__ and sys.argv[1].isalnum()
now=lambda:datetime.datetime.now().astimezone().isoformat()
read=lambda p:json.loads(Path(p).read_bytes())
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
out=Path('runs')/sys.argv[1];out.mkdir()
def put(f,x):
    with (out/f).open('x',encoding='utf8') as h:json.dump(x,h,separators=(',',':'))
inputs=['protocol/tsb.md','runs/Z02/index.json','runs/Z03/manifest.json','runs/Z04/manifest.json','review/make_tsb.py','review/check_tsb.py']
md=dict(start=now(),command='python -I -B '+' '.join(sys.argv),host='protocol/host.json',budget=900,stage='retrospective evidence packaging',seed=None,inputs={p:sha(p) for p in inputs})
put('start.json',md)
try:
    idx=read(inputs[1]);local=read(inputs[2]);global_=read(inputs[3])
    assert local['status']==global_['status']=='success' and global_['inputs'][inputs[2]]==sha(inputs[2]) and local['inputs'][inputs[1]]==sha(inputs[1])
    files=[]
    for d in idx:
        name=f"{d['id']:02}.json";p=Path('runs/Z03')/name
        assert sha(p)==local['results'][name]
        z=read(p);assert z['id']==len(files)==d['id']
        # All paired minima. Retain attaining windows for unconfirmed comparisons.
        for h,x in z['domains'].items():
            x['witnesses']=[v[1] for v in x['rows'][0][1]]
            x['rows']=[[l,[v[0] for v in vs]] for l,vs in x['rows']]
        files.append(z|d)
    cases={}
    with (out/'tsb_locks.csv').open('x',newline='',encoding='utf8') as f:
        wr=csv.writer(f)
        wr.writerow(['panel','radius_pct','threshold_1e4','rule','cost','file','event_zero_based','start','end_exclusive'])
        for name,dig in sorted(global_['outputs'].items()):
            p=Path('runs/Z04')/name
            assert sha(p)==dig
            x=read(p);g,h=p.stem.split('-')
            cases[p.stem]=x
            for q in x['tests']:
                q.pop('elapsed')
                for i,sel,m in zip(x['ids'],q.get('locks',[]),x['moving']):
                    for t in sel:
                        j=m[t];d=idx[i]
                        wr.writerow([g,h,q['h'],q['typ'],q['k'],d['source'],j,*d['events'][j]])
    put('tsb.json',dict(files=files,cases=cases))
    md.update(status='success',exit_code=0,outputs={k:sha(out/k) for k in ['tsb.json','tsb_locks.csv']})
except BaseException:md.update(status='failed',trace=traceback.format_exc(),exit_code=1);raise
finally:md.update(end=now());put('manifest.json',md)
