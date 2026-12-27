"""Unsupervised offline reference configurations. No Label value is parsed."""
import os,sys,hashlib,json,zipfile,datetime,time,traceback,warnings,io,csv
from pathlib import Path
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
import numpy as np
import sklearn
from sklearn.ensemble import IsolationForest
from sklearn.cluster import KMeans
from sklearn.neighbors import LocalOutlierFactor,NearestNeighbors
from numpy.lib.stride_tricks import sliding_window_view as window
here=Path(__file__).resolve().parent
names=['IForest','LOF','KNN','SR','KMeansAD']
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def now():return datetime.datetime.now().astimezone().isoformat()
def save(p,x):
    with p.open('x',encoding='utf8') as f:json.dump(x,f,indent=1)
def z(x,axis,ddof):
    y=x-x.mean(axis,keepdims=True)
    v=x.std(axis,keepdims=True,ddof=ddof)
    return y/np.where(v>0,v,1.)
def rank_scores(x):
    u=z(x[:,None],0,0)
    w=z(window(x,100).copy(),0,0)
    a=IsolationForest(n_estimators=200,max_samples='auto',max_features=1,contamination=.1,random_state=0,n_jobs=1)
    forest=np.pad(-a.fit(w).decision_function(w),(50,49),mode='edge')
    lof=-LocalOutlierFactor(n_neighbors=50,novelty=True,contamination=.1,n_jobs=1).fit(u).negative_outlier_factor_
    knn=NearestNeighbors(n_neighbors=10,n_jobs=1).fit(u).kneighbors()[0][:,-1]
    ft=np.fft.fft((x-x.min())/np.ptp(x))
    amp=np.log(np.maximum(abs(ft),1e-12))
    half=amp[1:len(x)//2+1]
    ma=np.convolve(np.pad(half,(49,50),mode='edge'),np.full(100,0.01),mode='valid')
    trend=np.r_[amp[0],ma,ma[::-1] if len(x)%2 else ma[-2::-1]]
    sr=abs(np.fft.ifft(np.exp(amp-trend+1j*np.angle(ft))))
    kw=z(window(x,20).copy(),1,1)
    model=KMeans(20,random_state=0,n_init=10).fit(kw)
    error=np.linalg.norm(kw-model.cluster_centers_[model.labels_],axis=1)
    avg=np.convolve(error,np.ones(20))/np.convolve(np.ones_like(error),np.ones(20))
    a=np.column_stack((forest,lof,knn,sr,avg))
    assert a.shape==(len(x),5) and a.dtype==np.float64 and np.isfinite(a).all()
    return a,int((abs(ft)<1e-12).sum())
def main():
    assert __debug__ and sys.argv[1].isalnum()
    out=Path('runs')/sys.argv[1];out.mkdir()
    (out/'scores').mkdir()
    start=time.monotonic()
    files=['TSB-AD-U.zip','TSB-AD-U-Eva.csv','score.py']
    m=dict(stage='unlabeled offline scores',start=now(),command=sys.executable+' -I -B external/tsb/score.py '+out.name,seed=0,
           inputs={str((here/k).relative_to(Path.cwd()).as_posix()):sha(here/k) for k in files},
           python=sys.version,numpy=np.__version__,sklearn=sklearn.__version__,names=names,budget=900,host='protocol/host.json',files=[])
    m['inputs']['protocol/tsb.md']=sha('protocol/tsb.md')
    save(out/'start.json',m)
    try:
        assert sha(here/files[0])=='0c47020d3423723c70773736dbd800369f2b487328becbf339450d1ae5020961'
        assert sha(here/files[1])=='6f4e1d4ddbde195f9687f2c5a951b51faff54dda4b658d85f0c07e3e2879615a'
        selected=[t['file_name'] for t in csv.DictReader((here/files[1]).read_text().splitlines()) if t['file_name'].split('_')[1] in ('SMD','OPPORTUNITY')]
        assert len(set(selected))==len(selected)==60
        with zipfile.ZipFile(here/files[0]) as zf:
            for i,f in enumerate(selected):
                assert time.monotonic()-start<900
                member='TSB-AD-U/'+f
                with zf.open(member) as stream:
                    assert stream.readline().strip()==b'Data,Label'
                    x=np.fromiter((float(row.partition(b',')[0]) for row in stream),dtype=np.float64)
                assert len(x)>=100 and np.isfinite(x).all() and np.ptp(x)>0
                with warnings.catch_warnings(record=True) as notes:
                    warnings.simplefilter('always')
                    a,tiny=rank_scores(x)
                path=out/'scores'/f'{i:02}.npy'
                with path.open('xb') as fp:np.save(fp,a,allow_pickle=False)
                rec=dict(file=f,series=hashlib.sha256(x.tobytes()).hexdigest(),n=len(x),name=path.name,
                         sha=sha(path),tiny=tiny,distinct=[len(np.unique(col)) for col in a.T],warnings=[str(e.message) for e in notes])
                m['files'].append(rec)
                with (out/'progress.jsonl').open('a') as fp:print(json.dumps(rec),file=fp)
                if (i+1)%10==0:print(i+1,time.monotonic()-start,flush=True)
        m.update(status='success',exit_code=0)
    except BaseException:
        m.update(status='failure',trace=traceback.format_exc(),exit_code=1)
        raise
    finally:
        m.update(end=now(),seconds=time.monotonic()-start);save(out/'manifest.json',m)
if __name__=='__main__':main()
