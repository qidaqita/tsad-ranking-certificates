"""Standard-library independent cost check from TSB-AD local minima. Run from bundle root."""
from pathlib import Path
import json,csv,sys,math,itertools,collections
from fractions import Fraction as F
assert __debug__
def unique(pairs):
    d=dict(pairs)
    assert len(d)==len(pairs)
    return d
def agg(t,s):
    assert len(t)==len(s)
    return [sum(c)/len(t) for c in zip(*(a[tuple(x)] for a,x in zip(t,s)))]
def solve(tab,j,k):
    # Upper-bound achievable lead against one rival via exact-cost DP.
    # Optimize each local cardinality independently, including the additive proxy.
    den=math.lcm(*(v[j].denominator for a in tab for v in a.values()))
    opt={0:0}
    for menu in tab:
        bysize={}
        for m,v in menu.items():
            size=len(m)
            if size<=k:
                z=int(v[j]*den)
                bysize[size]=max(bysize.get(size,z),z)
        nxt={}
        for c,g in bysize.items():
            for b,u in opt.items():
                if c+b<=k:nxt[b+c]=max(nxt.get(b+c,u+g),u+g)
        opt=nxt
    return F(max(opt.values()),den*len(tab))
def check(files,group,h,x,rows):
    source=[d for d in files if group in ('all',d['group'])]
    ids=[d['id'] for d in source]
    assert ids==x['ids']
    means=[sum(F(d['auc'][k]) for d in source)/len(ids) for k in range(5)]
    a,*r=sorted(range(5),key=lambda i:-means[i])
    assert means[a]>means[r[0]] and [a]+r==x['order']
    shared=[];interval=[];approx=[]
    for d,moving in zip(source,x['moving'],strict=True):
        w=d['domains'][h]
        assert w['moving']==moving==[i for i,(l,u) in enumerate(d['events']) if (u-l)*int(h)>=100]
        s={};t={}
        for locks,vals in w['rows']:
            key=tuple(moving.index(i) for i in locks)
            assert key==tuple(sorted(set(key))) and key not in s
            row={tuple(p):F(v) for p,v in zip(d['pairs'],vals,strict=True)}
            s[key]=tuple(row[a,j] for j in r)
            t[key]=tuple(row[a,5]+row[5,j] for j in r)
            assert all(-1<=lo<=hi<=1 for lo,hi in zip(t[key],s[key]))
        full=tuple(range(len(moving)))
        assert len(s)==2**len(full)
        assert s[full]==t[full]==tuple(F(d['auc'][a])-F(d['auc'][j]) for j in r)
        for k in s:
            for i in k:
                smaller=tuple(v for v in k if v!=i)
                assert all(b<=c for b,c in zip(s[smaller]+t[smaller],s[k]+t[k]))
        shared.append(s);interval.append(t)
        approx.append({k:tuple(sum((s[(i,)][j] for i in k),v*(1-len(k))) for j,v in enumerate(s[()])) for k in s})
    blank=[()]*len(ids)
    for name,tab in [('shared',shared),('interval',interval)]:
        assert agg(tab,blank)==list(map(F,x[name]))
    path=list(map(F,x['path']))
    assert len(path)==len(x['steps'])+1 and path[0]==min(agg(shared,blank))
    available={(d,i) for d,v in enumerate(x['moving']) for i in range(len(v))}
    base=list(map(sum,zip(*(v[()] for v in shared))))
    assert len(available)==len(x['steps'])
    for (d,i),value in zip(x['steps'],path[1:]):
        def improvement(pair):
            f,b=pair
            prev=blank[f]
            nxt=tuple(sorted(prev+(b,)))
            return [p+u-v for p,u,v in zip(base,shared[f][nxt],shared[f][prev])]
        assert (d,i)==min(available,key=lambda u:(-min(improvement(u)),u))
        base=improvement((d,i));blank[d]=tuple(sorted(blank[d]+(i,)))
        assert min(base)/len(source)==value
        available.remove((d,i))
    assert len(x['tests'])==9 and {(q['typ'],q['h']) for q in x['tests']}==set(itertools.product(['shared','interval','additive'],[0,50,100]))
    for q in x['tests']:
        k=q['k'];delta=F(q['h'],10000);rule=q['typ']
        assert q['status']=='solved'
        tab={'shared':shared,'interval':interval,'additive':approx}[rule]
        if rule=='shared':
            g=next((i for i,p in enumerate(path) if p>delta),None)
            assert g==q['greedy_k'] and (g==k or g>k)
        if k is not None:
            plan=q['locks']
            assert type(k)==int and sum(map(len,plan))==k
            assert min(agg(tab,plan))==F(q['predicted'])>delta
            assert min(agg(shared,plan))==F(q['actual'])
            for d,m,p in zip(source,x['moving'],plan):
                for i in p:
                    rows.append(list(map(str,[group,h,q['h'],rule,k,d['source'],m[i],*d['events'][m[i]]])))
        if k!=0:
            limit=sum(map(len,x['moving'])) if k is None else k-1
            assert any(solve(tab,j,limit)<=delta for j in range(4))
    print(group,h,round(float(min(map(F,x['shared']))),9),[q['k'] for q in x['tests']])
def main(root):
    z=json.loads((root/'tsb.json').read_bytes(),object_pairs_hook=unique)
    fs=z['files'];cs=z['cases']
    assert [d['id'] for d in fs]==list(range(60)) and sum(len(d['events']) for d in fs)==121
    assert collections.Counter(d['group'] for d in fs)=={'SMD':33,'OPPORTUNITY':27}
    assert len({d['labels'] for d in fs})==18 and len({d['series'] for d in fs})==60
    assert len(cs)==6
    rows=[]
    for g,h in itertools.product(['all','SMD','OPPORTUNITY'],['10','20']):
        check(fs,g,h,cs[g+'-'+h],rows)
    with (root/'tsb_locks.csv').open() as f:assert sorted(list(csv.reader(f))[1:])==sorted(rows)
    print('54 decisions from supplied minima, 6 exact greedy paths, all original event coordinates checked.')
if __name__=='__main__':main(Path(sys.argv[1] if len(sys.argv)>1 else '.'))
