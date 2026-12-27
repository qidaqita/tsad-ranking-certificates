"""Pure Python verification of paired local minima on NAB.
The optimizer used positive-run endpoint layers. Here we partition the NEGATIVES
into independent spacings and maximize their rank differences by exact length.
python -I -S -B review/check_spacings.py [ROOT]
"""
import itertools,json,sys
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
def get(p):return json.loads(p.read_bytes())
def seq(p):return map(json.loads,p.read_bytes().splitlines())
def rerank(column):
    counts=Counter(column);s=0;values={}
    for x,c in sorted(counts.items()):
        values[x]=2*s+c+1;s+=c
    return [values[x] for x in column]
def points(file,cut):
    u=[(max(0,s-cut),e-cut) for s,e in file['iv'] if e>cut]
    assert len(u)==len(file['iv']) and all(0<=s<e<=file['n']-cut and (i==0 or u[i-1][1]<s)
                                              for i,(s,e) in enumerate(u))
    return u
def gap_auc(P,w):
    p=sum(e-s for s,e in w);n=len(P)-1
    assert 0<p<n
    return F(sum(P[e]-P[s] for s,e in w)-p*(p+1),2*p*(n-p))
def prep(data,trim):
    D=len(data['files']);models=data['models']
    assert D==25 and len(set(models))==len(models)==6
    files=[];ave={k:F(0) for k in models}
    for file in data['files']:
        cut=min(750,file['n']*15//100)*trim;n=file['n']-cut
        iv=points(file,cut)
        prefix={}
        for key,rank in zip(models,file['ranks'],strict=True):
            assert len(rank)==file['n'] and rerank(rank)==rank
            r=rerank(rank[cut:]);assert sum(r)==n*(n+1)
            H=prefix[key]=list(itertools.accumulate(r,initial=0))
            ave[key]+=gap_auc(H,iv)/D
        files.append((n,iv,prefix))
    order=sorted(ave,key=lambda k:-ave[k])
    assert ave[order[0]]>ave[order[1]]
    return files,order,ave

def combine(left,right):
    if len(left)<len(right):left,right=right,left
    if len(right)==1:return [x+right[0] for x in left]
    c=[-10**30]*(len(left)+len(right)-1)
    for k,v in enumerate(right):
        for j,x in enumerate(left,k):
            a=x+v
            if c[j]<a:c[j]=a
    return c
def spacing(H,a,b,c,d,minimum):
    # Last end x in [a,b], next start y in [c,d]. Negative length y-x.
    lo=max(minimum,c-b);hi=d-a
    assert lo<=hi
    r=[-10**30]*(hi-lo+1)
    for x in range(a,b+1):
        z=H[x]
        for t,y in enumerate(range(max(c,x+minimum),d+1),max(c,x+minimum)-x-lo):
            v=H[y]-z
            if r[t]<v:r[t]=v
    assert min(r)>-10**30
    return lo,r
def local(H,iv,pct):
    n=len(H)-1
    assert H[0]==H[n]==0
    assert n<=10**6 and len(iv)<=5
    cache={}
    def solve(fixed):
        ln=0;opt=[0];last=(0,0)
        for i,(s,e) in enumerate(iv+[(n,n)]):
            r=0 if i in fixed else (e-s)*pct//100
            left=(max(s-r,0),s+r)
            right=(e-r,min(e+r,n))
            # No event can vanish, even if the preceding or following
            # negative gap is minimized independently.
            assert i==len(iv) or left[1]<right[0]
            key=(*last,*left,int(0<i<len(iv)))
            if key not in cache:cache[key]=spacing(H,*key)
            k,values=cache[key];ln+=k
            opt=combine(opt,values);last=right
        # The complement has the opposite rank contrast. Ignore single-class labels.
        return min(F(-v,2*q*(n-q)) for q,v in enumerate(opt,ln) if 0<q<n)
    return solve
def check(root):
    ra=get(root/'runs/H01/ranks.json');L=get(root/'runs/H01/local.json')['panels']
    D={f"{int(x['trim'])}-{x['pct']}":x for x in seq(root/'runs/D05/raw.jsonl')}
    assert len(D)==len(L)==8 and D.keys()==L.keys()
    pairs={}
    for i,v in enumerate(seq(root/'runs/HV01/pairs.jsonl')):
        key=(v['trim'],v['file'],v['detector'],tuple(map(tuple,v['windows'])))
        assert key not in pairs and v['id']==i
        pairs[key]=v
    used=set();tests=0;cross=0
    for trim in (0,1):
        data,order,_=prep(ra,trim)
        for pct in (5,10,20,40):
            tag=f'{trim}-{pct}';panel=L[tag]
            assert order==panel['order']==D[tag]['order']
            for i,((n,iv,V),doc,src) in enumerate(zip(data,panel['files'],D[tag]['files'],strict=True)):
                assert doc['case']==src['case']==ra['files'][i]['case']
                assert list(map(list,iv))==doc['iv']==src['iv'] and doc['n']==src['n']==n
                assert len(iv)<=5 and all(0<=s<e<=n for s,e in iv)
                expected={tuple(m):v for m,v in src['table']}
                lines={tuple(m):v for m,v in doc['rows']}
                feasible={a for k in range(len(iv)+1) for a in itertools.combinations(range(len(iv)),k)}
                assert set(lines)==set(expected)==feasible and len(lines)==len(doc['rows'])==len(src['table'])
                leader,*opp=order
                for j,rival in enumerate(opp):
                    H=[a-b for a,b in zip(V[leader],V[rival],strict=True)]
                    solve=local(H,iv,pct)
                    for mask,row in lines.items():
                        g,w=row[j];w=tuple(map(tuple,w))
                        assert len(row)==len(opp) and len(iv)==len(w)
                        for t,((x,y),(a,b)) in enumerate(zip(w,iv)):
                            r=0 if t in mask else (b-a)*pct//100
                            assert 0<=x<y<=n and (not t or w[t-1][1]<x) and max(abs(x-a),abs(y-b))<=r
                        assert F(g)==F(expected[mask][j])==gap_auc(V[leader],w)-gap_auc(V[rival],w)
                        # Fresh optimization. The supplied values never enter the recurrence.
                        assert solve(mask)==F(g),(tag,i,j,mask)
                        for a in (leader,rival):
                            k=(trim,i,a,w)
                            if k in used:continue
                            v=pairs[k];p=sum(y-x for x,y in w);den=p*(n-p)
                            assert 0<p==v['positives'] and n==v['n'] and v['wins']>=0 and v['ties']>=0
                            assert v['wins']+v['ties']<=den
                            assert F(2*v['wins']+v['ties'],2*den)==gap_auc(V[a],w)
                            used.add(k)
                        tests+=1
                for (a,b),(c,d) in zip(iv,iv[1:]):
                    cross+=int(b+(b-a)*pct//100>=c-(d-c)*pct//100)
    assert used==pairs.keys() and tests==5840
    return dict(verified_minima=tests,overlapping_neighbor_bands=cross,distinct_pair_counts=len(used))
if __name__=='__main__':
    assert __debug__ and len(sys.argv)<=2
    print(json.dumps(check(Path(sys.argv[1] if len(sys.argv)>1 else '.')),sort_keys=True))
