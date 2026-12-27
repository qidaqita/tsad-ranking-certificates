"""Propose checkable answers, including failures of every single weighted bound.
Regenerate lower bounds for the supplied NAB plans with python -I -B review/regenerate.py
The LP chooses candidates only. The separate checker decides validity.
"""
import sys, time, json, datetime, traceback, hashlib, math
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import numpy as np
import scipy
from scipy.optimize import linprog
now=lambda:datetime.datetime.now().astimezone().isoformat()
sha=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_bytes().decode('utf-8-sig'))
def lines(p):return list(map(json.loads,Path(p).read_text().splitlines()))
def write(p,x):
    with p.open('x',encoding='utf8') as f:json.dump(x,f,separators=(',',':'))
def encode(sets):return [sum(1<<i for i in s) for s in sets]
def dot(x,w):return sum(a*b for a,b in zip(x,w,strict=True))
def integerize(w):
    z=[max(0,round(10**10*float(x))) for x in w]
    g=math.gcd(*z)
    return [a//g for a in z]

class Prover:
    def __init__(self,tables):
        t=[{encode([s])[0]:list(map(F,v)) for s,v in rows} for rows in tables]
        self.D=len(t)
        self.r=len(t[0][0])
        self.h=math.lcm(10000,*(f.denominator for a in t for v in a.values() for f in v))
        self.v=[{s:tuple(int(x*self.h) for x in v) for s,v in rows.items()} for rows in t]
        self.options=[list(v) for v in self.v]
        self.units=[[int(i==j) for i in range(self.r)] for j in range(self.r)]
        self.total=self.h*self.D
    def score(self,plan):
        return tuple(map(sum,zip(*(self.v[d][s] for d,s in enumerate(plan)))))
    def price(self,w,opts):
        # Budget indexed DP with traceback. No dual pricing decisions are trusted by the checker.
        B=self.b
        vals=[0]*(B+1)
        pred=[]
        for d,row in enumerate(opts):
            costs={}
            for s in row:
                a=s.bit_count()
                if a<=B:costs[a]=max(costs.get(a,(-self.total*sum(w)-1,0)),(dot(w,self.v[d][s]),s))
            vs=[None]*(B+1)
            parent=[None]*(B+1)
            for c,(x,s) in sorted(costs.items()):
                for j in range(c,B+1):
                    if vals[j-c] is None:continue
                    q=x+vals[j-c]
                    if vs[j] is None or q>vs[j]:vs[j]=q;parent[j]=s
            vals=vs;pred.append(parent)
        if vals[B] is None:return None
        path=[]
        for a in reversed(pred):
            s=a[B];path.append(s);B-=s.bit_count()
        path.reverse()
        assert dot(self.score(path),w)==vals[self.b]
        return path
    def find(self,opts,depth=0):
        stats['nodes']+=1
        if stats['nodes']>10**6 or time.monotonic()-start>900:raise TimeoutError
        paths={}
        def price(w):
            p=self.price(w,opts)
            if p is None:return True
            a=self.score(p)
            if dot(a,w)<=self.T*sum(w):return True
            paths.setdefault(a,p)
            return False
        for w in self.units:
            if price(w):return {'w':w}
        for it in range(128):
            # Minimize the largest weighted gain among the currently proposed plans.
            rows=[[((a-self.T)/self.total)*1000 for a in v]+[-1.] for v in paths]
            z=linprog([0.]*self.r+[1.],A_ub=rows,b_ub=[0.]*len(rows),
                 A_eq=[[1.]*self.r+[0.]],b_eq=[1.],bounds=[(0,None)]*self.r+[(None,None)],
                 method='highs-ds',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
            stats['lp_calls']+=1
            if not z.success:raise ArithmeticError(z.message)
            mix=integerize(-z.ineqlin.marginals)
            wins=all(dot(col,mix)>self.T*sum(mix) for col in zip(*paths))
            if wins:
                support=[[w,p] for w,p in zip(mix,paths.values()) if w]
                if depth==0:self.obstruction=support
                choices=[]
                for d,local in enumerate(opts):
                    for i in range((len(self.v[d])-1).bit_length()):
                        prob=sum(w for w,p in support if (p[d]>>i)&1)
                        if 0<prob<sum(mix):choices.append((min(prob,sum(mix)-prob),d,i))
                if not choices:raise ValueError(('feasible below original budget',support))
                _,d,i=max(choices)
                def child(a):
                    o=opts.copy();o[d]=[s for s in opts[d] if ((s>>i)&1)==a]
                    return self.find(o,depth+1)
                return [d,i,child(0),child(1)]
            w=integerize(z.x[:-1])
            n=len(paths)
            if price(w):return {'w':w}
            if n==len(paths):raise ArithmeticError(('non-separating weight',w,z.fun,depth))
        raise TimeoutError('pricing cap')
    def proof(self,t,k,locks):
        ans={'t':t,'k':k,'plan':encode(locks) if k is not None else None}
        if k is not None and k>0:
            self.b=k-1
            self.T=self.total*t//10000
            self.obstruction=None
            ans['lower']=self.find(self.options)
            if self.obstruction is not None:ans['obstruction']=self.obstruction
        return ans


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    start=time.monotonic()
    stats=Counter()
    files=['panels.json','runs/D05/raw.jsonl']
    original=read('proof.json')
    tables={f"NAB-{int(a['trim'])}-{a['pct']}":[f['table'] for f in a['files']] for a in lines(files[1])}
    proof={'sha256':{p:sha(p) for p in files},'cases':{}}
    for key,curve in read('panels.json').items():
        generator=Prover(tables[key])
        entries=proof['cases'][key]=[]
        for (t,k),z in zip(curve,original['cases'][key],strict=True):
            locks=None if k is None else [[j for j in range(mask.bit_length()) if mask>>j&1] for mask in z['plan']]
            entries.append(generator.proof(t,k,locks))
    write(Path('regenerated.json'),proof)
    print(dict(stats))
