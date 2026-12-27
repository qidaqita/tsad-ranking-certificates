"""Reproduce cost intervals for downward-rounded local AUROC differences."""
import csv
import hashlib
import io
import json
import sys
from fractions import Fraction as F
from pathlib import Path

def cost(files, cut):
    """Exact minimum number of confirmations with all integer totals > cut."""
    totals = [sum(f[0][1][j] for f in files) for j in range(4)]
    active = [j for j in range(4) if totals[j] <= cut]
    if not active:
        return 0
    if any(sum(max(v[j] for _, v in f) for f in files) <= cut for j in active):
        return None
    # For a single binding column maximize integer gain at each cost.
    if len(active) == 1:
        j = active[0]
        best = [0]
        for f in files:
            opt = {}
            for k, v in f:
                opt[k] = max(opt.get(k, 0), v[j] - f[0][1][j])
            nxt = [-1] * (len(best) + max(opt))
            for i, a in enumerate(best):
                for k, b in opt.items():
                    nxt[i+k] = max(nxt[i+k], a+b)
            assert min(nxt) >= 0
            best = nxt
        return next(i for i, x in enumerate(best) if x + totals[j] > cut)
    # Capping is safe after subtracting each file's minimum (all gains >= 0).
    target = tuple(cut+1-totals[j] for j in active)
    states = {tuple(0 for _ in active): 0}
    for f in files:
        nxt = {}
        for k, v in f:
            gain = tuple(v[j]-f[0][1][j] for j in active)
            assert min(gain) >= 0
            for prev, b in states.items():
                key = tuple(min(t, u+w) for t,u,w in zip(target, prev, gain, strict=True))
                nxt[key] = min(nxt.get(key, b+k), b+k)
        states = nxt
    return states.get(target)

def evaluate(path):
    raw = path.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == 'd57edfa5275efa5afdd23cf81da7b3046cb74c382ec20e7e1b6c5c940bd5bfb2'
    data = json.loads(raw)
    out = io.StringIO()
    csvout = csv.writer(out, lineterminator='\n')
    csvout.writerow('panel radius delta M lower upper resolved exact greedy additive additive_valid'.split())
    count = 0
    for name, x in sorted(data['cases'].items()):
        panel, rad = name.split('-')
        a, *rivals = x['order']
        tables = []
        for i in x['ids']:
            f = data['files'][i]
            indices = [f['pairs'].index([a,j]) for j in rivals]
            rows = sorted((len(locks), tuple(F(vals[j]) for j in indices))
                          for locks, vals in f['domains'][rad]['rows'])
            assert rows[0][0] == 0 and len(indices) == 4
            assert all(u <= v for col in zip(*(v for _,v in rows))
                       for u, v in [(col[0], min(col)), (max(col), col[-1])])
            tables.append(rows)
        d = len(tables)
        for power in range(1, 8):
            scale = 10**power
            files = [[(k, tuple(g.numerator*scale//g.denominator for g in v))
                      for k,v in rows] for rows in tables]
            for h in (0, 50, 100):
                delta = F(h, 10000)
                bound = d*scale*h//10000
                lower, upper = cost(files, bound-d), cost(files, bound)
                tests = {q['typ']:q for q in x['tests'] if q['h'] == h}
                q, approx = tests['shared'], tests['additive']
                exact = q['k']
                valid = 'NA' if approx['k'] is None else int(F(approx['actual']) > delta)
                fmt = lambda k: 'inf' if k is None else k
                assert exact is None or (lower is not None and lower <= exact)
                assert upper is None or (exact is not None and exact <= upper)
                csvout.writerow([panel,rad,delta,scale,fmt(lower),fmt(upper),int(lower==upper),
                                 fmt(exact),fmt(q['greedy_k']),fmt(approx['k']),valid])
                count += 1
    assert count == 126
    return out.getvalue().encode('ascii')

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    result = evaluate(Path(sys.argv[1] if len(sys.argv)>1 else 'tsb.json'))
    if len(sys.argv)>2:
        assert Path(sys.argv[2]).read_bytes() == result
        print('Verified all 126 cost intervals')
    else:
        sys.stdout.buffer.write(result)
