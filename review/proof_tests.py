"""Independent negative controls and small-case exhaustive comparisons. Standard library."""
import itertools,sys,copy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_proof import load,prepare,claim,excludes
folder=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]
file=Path(sys.argv[2]) if len(sys.argv)>2 else folder/'proof.json'
proof=load(file.read_bytes())
checks=[]
def expect_reject(name,fn):
    try:fn()
    except (ValueError,KeyError,TypeError):checks.append(name);return
    raise RuntimeError(name)
if not __debug__:raise RuntimeError('Do not use -O')
# All two-rival, two-file monotone one-bit tables on {-1,0,1}, including equalities.
pairs=list(itertools.combinations_with_replacement((-1,0,1),2))
n=0
for columns in itertools.product(pairs,repeat=4):
    t=[list(zip(*columns[:2])),list(zip(*columns[2:]))]
    for w in [(1,0),(0,1),(1,1),(1,2)]:
        for b in [0,1,2]:
            for h in [-1,0,1]:
                exact=max(sum(w[j]*(t[0][x][j]+t[1][y][j]) for j in [0,1])
                          for x,y in itertools.product((0,1),repeat=2) if x+y<=b)
                assert excludes(t,[range(2),range(2)],list(w),b,h)==(exact<=sum(w)*h)
                n+=1
p=next(d for d in map(load,(folder/'runs/D05/raw.jsonl').read_bytes().splitlines()) if d['trim'] and d['pct']==20)
g=[f['table'] for f in p['files']]
m=[len(f['iv']) for f in p['files']]
tab,h=prepare(g,m,5)
a=next(a for a in proof['cases']['NAB-1-20'] if a['t']==25)
def mutate(name,alter):
    e=copy.deepcopy(a);alter(e)
    expect_reject(name,lambda:claim(tab,h,25,13,e))
def leaf(e):
    node=e['lower']
    while isinstance(node,list):node=node[2]
    return node
mutate('missing branch',lambda e:e['lower'].pop())
mutate('negative weight',lambda e:leaf(e).update(w=[1,1,1,1,-1]))
mutate('all zero',lambda e:leaf(e).update(w=[0]*5))
mutate('fractional weight',lambda e:leaf(e).update(w=[1.0]*5))
mutate('invalid bit',lambda e:e['lower'].__setitem__(1,9999))
mutate('skip obstruction',lambda e:e.pop('obstruction'))
mutate('one pure plan only',lambda e:e.update(obstruction=e['obstruction'][:1]))
mutate('over budget distribution',lambda e:e['obstruction'][0].__setitem__(1,e['plan']))
mutate('missing plan',lambda e:e.pop('plan'))
mutate('wrong cost',lambda e:e.update(k=12))
mutate('wrong margin',lambda e:e.update(t=24))
mutate('zero plan',lambda e:e.update(plan=[0]*25))
mutate('invalid mask',lambda e:e['plan'].__setitem__(0,2**m[0]))
expect_reject('duplicate key',lambda:load('{"k":1,"k":2}'))
expect_reject('omitted row',lambda:prepare([g[0][1:]],m[:1],5))
expect_reject('duplicate row',lambda:prepare([g[0]+[g[0][0]]],m[:1],5))
expect_reject('decrease',lambda:prepare([[[[],['0']],[[0],['-1']]]],[1],1))
# Threshold equality rejects an incumbent, succeeds as a lower bound.
tt,scale=prepare([[[[],['1/200']],[[0],['1/100']]]],[1],1)
expect_reject('equality at upper',lambda:claim(tt,scale,50,0,dict(t=50,k=0,plan=[0])))
assert claim(tt,scale,50,1,dict(t=50,k=1,plan=[1],lower=dict(w=[1])))==('single',1)
assert claim(tt,scale,100,None,dict(t=100,k=None,plan=None))==('infeasible',0)
expect_reject('false infeasibility',lambda:claim(tt,scale,50,None,dict(t=50,k=None,plan=None)))
print(n,'scalar upper bounds matched brute force, equality checks passed,',len(checks),'invalid inputs rejected')
print(', '.join(checks))

