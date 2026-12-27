"""Display and verify one or all NAB counterexamples. No solver imports.
Run from the extracted directory. --show takes a zero-based F01 index.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import sys,io,json,csv,argparse,itertools
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_spacings import prep,get,seq,gap_auc
def txt(v):return format(float(v),'.9f')
def split(key):
    return [tuple(map(int,w.split('.'))) for w in key.split()]
def intervals(w):
    return ' '.join(f'[{x},{y})' for x,y in w)
class Review:
    def __init__(self,root):
        self.d,self.names,self.nom=prep(get(root/'runs/H01/ranks.json'),1)
        self.src=get(root/'runs/H01/local.json')['panels']['1-20']['files']
        self.tab=[{tuple(m):v for m,v in f['rows']} for f in self.src]
        self.core=get(root/'runs/H02/sets.json')
        self.cases=get(root/'runs/F01/sets.json')
        self.first={x['index']:x for x in seq(root/'runs/HV01/first.jsonl')}
        self.counts=list(seq(root/'runs/HV01/pairs.jsonl'))
        self.rep={r['key']:r for r in get(root/'runs/F02/repairs.json')}
        self.ex=get(root/'runs/H02/examples.json')
        self.focus=get(root/'runs/H02/summary.json')['first_nab']
        self.idx=next(i for i,v in enumerate(self.cases) if v['key']==self.focus)
        assert len(self.cases)==1053 and len(self.first)==1039 and self.idx==996
        assert set(self.first)=={i for i,c in enumerate(self.cases) if c['b'] is not None}
    def loc(self,event):
        i,j=event
        return self.src[i]['case']+'#'+str(j)
    def label(self,L):
        return ', '.join(''+self.loc(e)+'' for e in L) or 'none'
    def replay(self,masks,col,key,b,gap,ids=None,added=()):
        a=self.names[0];r=self.names[1+col];D=len(self.d)
        locks=set(split(key))|set(added)
        change=[];files=[];aucs={j:F(0) for j in self.names}
        for i,((n,iv,P),mask,f) in enumerate(zip(self.d,masks,self.tab,strict=True)):
            assert {j for u,j in locks if u==i}<=set(mask)
            local,w=f[tuple(mask)][col]
            W=[tuple(v) for v in w]
            assert len(W)==len(iv)
            for j,(x,y) in enumerate(W):
                s,e=iv[j];rad=(e-s)//5
                assert 0<=x<y<=n and (not j or W[j-1][1]<x)
                assert max(abs(x-s),abs(y-e))<=rad
                assert (j in mask)==((x,y)==(s,e))
                if (s,e)!=(x,y):change.append((i,j))
            y={j:gap_auc(P[j],W) for j in self.names}
            assert y[a]-y[r]==F(local)
            for j in self.names:aucs[j]+=y[j]/D
            if ids is not None:
                assert len(ids)==D and len(ids[i])==2
                for j,k in zip((a,r),ids[i]):
                    c=self.counts[k];p=sum(v-u for u,v in W)
                    assert c['id']==k and c['trim']==1 and c['file']==i and c['n']==n
                    assert c['detector']==j and c['windows']==w and c['positives']==p
                    assert F(2*c['wins']+c['ties'],2*p*(n-p))==y[j]
            files.append((i,W,y[a],y[r]))
        assert not locks.intersection(change) and len(change)==b
        assert aucs[a]-aucs[r]==F(gap)<=0 and aucs[r]==max(aucs.values())
        return dict(aucs=aucs,files=files,changed=change)
    def plan(self,index):
        c=self.cases[index];k=c['key'];p=self.first[index]
        assert c['b']==p['b'] and c['column']==p['column'] and p['key']==k
        assert c['first']==p['first'] and c['previous']==p['previous'] and F(p['previous'])>0>F(p['first'])
        x=self.replay(c['mask'],c['column'],k,c['b'],c['first'],p['pairs'])
        assert list(map(list,x['changed']))==p['changed']==self.core[k]['T']
        assert self.names[c['column']+1]==p['rival']
        return x
    def text(self,i):
        c=self.cases[i];k=c['key'];obj=self.core[k];r=self.names[c['column']+1]
        a=self.names[0];x=self.plan(i);b=c['b'];rep=self.rep[k]
        lines=[f'# NAB plan {i} under the 20% band','',
               'Warm-up removed. The event IDs and half-open row intervals are zero-based. Each confirmation fixes both recorded endpoints.','',
               '**Eleven confirmed events**','',self.label(split(k)), '',
               f'At most {b-1} changes leave a worst lead of {txt(F(c["previous"]))}. '
               f'With {b} changes the lead against {r} reaches {txt(F(c["first"]))}. '
               'The table evaluates every detector on the same windows. AUROC means give each file equal weight.','',
               '|Detector|Nominal|Reversal|','|---|---:|---:|']
        for j in self.names:lines.append(f'|{j}|{txt(self.nom[j])}|{txt(x["aucs"][j])}|')
        lines.extend(['','## Choosing one more confirmation','',
               f'{len(obj["I"])} choices prevent every failure with {b} changes. Of these, {len(obj["R"])} guarantee strict first place even without a cap. '
               'This statement assumes the selected event really is confirmed as recorded.','',
               '**Guarantees first place without a cap**','',self.label(obj['R']),'',
               '**Only postpones the first failure**','',
               ', '.join(self.loc(e)+f' (to {v})' for e,v in obj['later']) or 'none','',
               f'The best single addition, {self.loc(rep["add"][0])}, guarantees {txt(F(rep["best"]))}.',''])
        if k in self.ex:
            z=next(q for q in self.ex[k] if q['next_b'] and q['next_b']>b)
            lines.extend([f'For comparison, {self.loc(z["event"])} gives {txt(F(z["at_b"]["value"]))} through {b} changes, '
                          f'but at {z["next_b"]} changes admits {txt(F(z["next_fail"]["value"]))}.',''])
        lines.extend(['## One shortest reversal','',
               'Each file lists all its windows in chronological order. A movement of either or both endpoints counts once.','',
               f'|File|Nominal|Reversal|{a}|{r}|','|---|---|---|---:|---:|'])
        for j,W,va,vr in x['files']:
            lines.append(f'|{self.src[j]["case"]}|{intervals(self.d[j][1])}|{intervals(W)}|{txt(va)}|{txt(vr)}|')
        lines+=['','The displayed decimals are rounded. The calculation uses exact fractions. Earlier caps are checked by review/check_counts.py and the local minima by review/check_spacings.py.']
        return '\n'.join(lines)+'\n'
    def all(self):
        s=io.StringIO();w=csv.writer(s,lineterminator='\n')
        heads=['index','key','fewest_changes','previous_lead','first_lead','worst_rival','choices_blocking_all_shortest',
               'successful_choices','one_repair','repaired_lead']+self.names
        w.writerow(heads);count=Counter()
        for i in sorted(self.first):
            p=self.first[i];k=p['key'];r=self.rep[k];q=self.core[k]
            x=self.plan(i);count[p['rival']]+=1
            assert r['n_single']==len(q['R']) and r['add'][0] in q['R'] and F(r['best'])>0
            w.writerow([i,k,p['b'],txt(F(p['previous'])),txt(F(p['first'])),p['rival'],
                len(q['I']),len(q['R']),self.loc(r['add'][0]),txt(F(r['best'])),*[txt(x['aucs'][j]) for j in self.names]])
        assert count=={'numenta':697,'windowedGaussian':342}
        later=0
        for e in self.ex[self.focus]:
            if e['next_b'] is None:continue
            v=e['next_fail'];added=[tuple(e['event'])]
            self.replay(v['mask'],v['column'],self.focus,e['next_b'],v['value'],added=added)
            later+=1
        return s.getvalue(),self.text(self.idx),dict(tight_reversals=len(self.first),replayed_after_addition=later,rivals=dict(count))
def main():
    assert __debug__
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,default=Path('.'))
    sel=p.add_mutually_exclusive_group();sel.add_argument('--show',type=int);sel.add_argument('--write',type=Path)
    args=p.parse_args();a=Review(args.root)
    if args.show is not None:
        if args.show not in a.first:p.error('Use an index listed in reversal-catalog.csv')
        print(a.text(args.show),end='');return
    catalog,example,report=a.all()
    for name,out in [('reversal-catalog.csv',catalog),('first-failure.md',example)]:
        if args.write:
            args.write.mkdir(exist_ok=True,parents=True)
            with (args.write/name).open('x',encoding='utf8',newline='\n') as f:f.write(out)
        else:assert (args.root/name).read_bytes()==out.encode()
    print(json.dumps(report,sort_keys=True))
if __name__=='__main__':main()
