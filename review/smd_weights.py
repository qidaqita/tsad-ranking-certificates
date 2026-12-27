"""Sensitivity to equal weight per recorded label pattern, SMD subset.

After regenerating Z01, Z02, Z03 as described in the software README:
    python -I -S -B review/smd_weights.py runs NEW_DIRECTORY

Requires Python 3.10+ and only the standard library. This post-hoc analysis
changes file weights only. Confirming one recorded event still locks its two
endpoints in just that file. Groups never change after a perturbation.
The lower-bound calculations are conditional on the regenerated Z03 local
tables. For each extremum the JSON points to the Z03 minimizing windows.
No independence of benchmark channels or annotation errors is inferred.
"""
import argparse
from collections import Counter
import csv
from fractions import Fraction as Q
import hashlib
import json
from math import lcm
from pathlib import Path


NAMES = ('IForest', 'LOF', 'KNN', 'SR', 'KMeansAD')
RADII = (10, 20)
MARGINS = (Q(0), Q(1, 200), Q(1, 100))


def require(ok, what):
    if not ok:
        raise ValueError(what)


def unique_pairs(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), 'duplicate JSON keys')
    return obj


def read(runs, key, digests):
    content = (runs / key).read_bytes()
    digests[key] = hashlib.sha256(content).hexdigest()
    return json.loads(content, object_pairs_hook=unique_pairs)


def signature(f):
    return f['n'], tuple(tuple(x) for x in f['events'])


def validate_index(index):
    files = sorted((f for f in index if f['group'] == 'SMD'), key=lambda f: f['id'])
    require([f['id'] for f in files] == list(range(33)), 'expected SMD IDs 0..32')
    require(len({f['source'] for f in files}) == 33, 'duplicate file')
    require(len({f['series'] for f in files}) == 33, 'duplicate series')
    require(sum(len(f['events']) for f in files) == 82, 'incorrect event count')
    for f in files:
        n, events = signature(f)
        y = bytearray(n)
        prev = -1
        for a, b in events:
            require(prev < a < b <= n, 'invalid nominal label run')
            y[a:b] = b'\x01' * (b-a)
            prev = b
        require(0 < sum(y) == f['p'] < n, 'invalid label cardinality')
        require(hashlib.sha256(y).hexdigest() == f['labels'], 'wrong label hash')
        require(len(f['auc']) == len(NAMES) and
                all(0 <= Q(x) <= 1 for x in f['auc']), 'invalid nominal AUC')
    counts = Counter(map(signature, files))
    require(len(counts) == len({f['labels'] for f in files}) == 10, 'label grouping')
    return files, counts


def local_table(f, raw, radius, leader, rivals):
    """Keep every subset, even if some rows are dominated."""
    n, events = signature(f)
    require(raw['id'] == f['id'], 'wrong file ID')
    pairs = list(map(tuple, raw['pairs']))
    require(len(set(pairs)) == len(pairs), 'duplicate comparison')
    cols = [pairs.index((leader, j)) for j in rivals]
    rs = [(b-a)*radius//100 for a, b in events]
    mov = [k for k, r in enumerate(rs) if r]
    dom = raw['domains'][str(radius)]
    require(dom['moving'] == mov and f['settings'][str(radius)]['radius'] == rs,
            'wrong movable events')
    table = {}
    row_ids = {}
    for line, (mask, values) in enumerate(dom['rows']):
        k = tuple(mask)
        require(all(type(t) is int and t in mov for t in k)
                and list(k) == sorted(set(k)) and k not in table,
                'malformed or duplicate mask')
        require(len(values) == len(pairs), 'incomplete row')
        for col in cols:
            gap, windows = values[col]
            require(-1 <= Q(gap) <= 1, 'invalid AUROC gap')
            last, p = -1, 0
            for e, ((s, t), (a, b)) in enumerate(zip(events, windows, strict=True)):
                r = 0 if e in k else rs[e]
                require(type(a) is int and type(b) is int and last < a < b <= n
                        and max(abs(s-a), abs(t-b)) <= r, 'invalid Z03 witness')
                last = b
                p += b-a
            require(0 < p < n, 'invalid class count')
        table[k] = tuple(Q(values[c][0]) for c in cols)
        row_ids[k] = line
    require(len(table) == 1 << len(mov), 'missing lock masks')
    nominal = list(map(Q, f['auc']))
    require(table[tuple(mov)] == tuple(nominal[leader]-nominal[j] for j in rivals),
            'inconsistent fully confirmed comparison')
    for k, v in table.items():
        for e in k:
            prev = table[tuple(x for x in k if x != e)]
            require(all(x <= y for x, y in zip(prev, v)), 'nonmonotone column')
    return table, row_ids, cols


def score(tab, plan, w):
    return tuple(sum(u*x for u, x in zip(w, c, strict=True)) for c in
                 zip(*(t[m] for t, m in zip(tab, plan, strict=True)), strict=True))


def profile(tables, w, j):
    """For a single rival return the exact maximum lead at EACH exact cost."""
    s = lcm(*((wt * row[j]).denominator for wt, t in zip(w, tables)
              for row in t.values()))
    dp = {0: (0, ())}
    for wt, t in zip(w, tables, strict=True):
        # Among masks of one cost keep the best for j, breaking ties
        # lexicographically. Other columns must be tested separately.
        local = {}
        for mask in sorted(t):
            k = len(mask)
            x = int(wt * s * t[mask][j])
            if k not in local or x > local[k][0]:
                local[k] = (x, mask)
        nxt = {}
        for old, (v, path) in dp.items():
            for k, (x, mask) in local.items():
                b = old + k
                candidate = (v+x, path+(mask,))
                if b not in nxt or candidate[0] > nxt[b][0] or (
                        candidate[0] == nxt[b][0] and candidate[1] < nxt[b][1]):
                    nxt[b] = candidate
        dp = nxt
    require(set(dp) == set(range(len(dp))), 'missing budget')
    ans = [(Q(dp[b][0], s), dp[b][1]) for b in range(len(dp))]
    require(all(x[0] <= y[0] for x, y in zip(ans, ans[1:])), 'nonmonotone optima')
    return ans


def analyze(files, counts, raw, radius, scheme):
    w = [Q(1, len(files)) if scheme == 'file' else
         Q(1, len(counts)*counts[signature(f)]) for f in files]
    require(sum(w) == 1, 'wrong total weight')
    levels = [sum(wt*Q(f['auc'][j]) for wt, f in zip(w, files))
              for j in range(len(NAMES))]
    leader, *rivals = sorted(range(len(NAMES)), key=lambda k: -levels[k])
    require(levels[leader] > levels[rivals[0]], 'nominal tie')
    parts = [local_table(f, x, radius, leader, rivals)
             for f, x in zip(files, raw, strict=True)]
    tabs = [x[0] for x in parts]
    blank = ((),)*len(files)
    gaps = score(tabs, blank, w)
    j = min(range(len(gaps)), key=gaps.__getitem__)
    # One rival governs the ENTIRE profile if the other empty-plan gaps
    # exceed its fully confirmed gap. Otherwise stop, never infer sharpness.
    ceiling = levels[leader] - levels[rivals[j]]
    require(all(g > ceiling for i, g in enumerate(gaps) if i != j),
            'single-rival proof inapplicable: use multi-rival search')
    dp = profile(tabs, w, j)
    require(dp[0][0] == gaps[j] and dp[-1][0] == ceiling,
            'wrong endpoint of cost profile')

    def references(plan):
        # Each list element corresponds to file id 0..32.
        # In Z03/dd.json, select domains[str(radius)].rows[row][1][col][1].
        return [[rows[m], cols[j]] for (_, rows, cols), m in zip(parts, plan)]

    def comparison(vec):
        return {NAMES[k]: str(x) for k, x in zip(rivals, vec)}

    decisions = []
    for delta in MARGINS:
        cost = next((b for b, (val, _) in enumerate(dp) if val > delta), None)
        upper = max((x for b, (x, _) in enumerate(dp) if cost is None or b < cost),
                    default=None)
        require(upper is None or upper <= delta, 'failing lower bound')
        info = dict(margin=str(delta), cost=cost,
                    cheaper_upper=None if upper is None else str(upper))
        if cost is not None:
            lead, plan = dp[cost]
            actual = score(tabs, plan, w)
            require(sum(map(len, plan)) == cost and min(actual) == lead > delta,
                    'witness failed')
            info.update(lead=str(lead), gaps=comparison(actual),
                        plan={f['source']: list(m) for f, m in zip(files, plan) if m},
                        witness=references(plan))
        else:
            require(ceiling <= delta, 'missing finite plan')
        decisions.append(info)
    return dict(radius=radius, weights=scheme, file_weights=list(map(str, w)),
                leader=NAMES[leader], limiting_rival=NAMES[rivals[j]],
                nominal_auroc=dict(zip(NAMES, map(str, levels))),
                nominal_gap=str(levels[leader]-levels[rivals[0]]),
                zero_gaps=comparison(gaps), zero_lead=str(gaps[j]),
                zero_witness=references(blank),
                masks=sum(map(len, tabs)), moving=len(dp)-1,
                optimum_by_exact_cost=[str(x) for x, _ in dp],
                decisions=decisions)


def run(runs):
    digests = {}
    files, counts = validate_index(read(runs, 'Z02/index.json', digests))
    raw = [read(runs, f"Z03/{f['id']:02}.json", digests) for f in files]
    cases = [analyze(files, counts, raw, r, mode)
             for r in RADII for mode in ('file', 'label_group')]
    return dict(scope='Post hoc. Separate file-event locks. Strict lead. No change cap.',
                detector_order=NAMES, multiplicities=sorted(counts.values()),
                files=[f['source'] for f in files], cases=cases, sha256=digests)


def decimal(x):
    return '' if x is None else f'{float(Q(x)):.12f}'


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('runs', type=Path, help='directory containing Z02 and Z03')
    ap.add_argument('output', type=Path, help='new output directory')
    opts = ap.parse_args()
    result = run(opts.runs)
    opts.output.mkdir(parents=True, exist_ok=False)
    (opts.output/'smd_weights.json').write_text(
        json.dumps(result, indent=2)+'\n', encoding='utf-8', newline='\n')
    with (opts.output/'smd_weights.csv').open('x', newline='', encoding='utf-8') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(['radius_pct', 'weights', 'leader', 'limiting_rival',
                         'nominal_gap', 'zero_lead', 'strict_margin', 'cost',
                         'cheaper_upper', 'lead_at_cost'])
        for case in result['cases']:
            for d in case['decisions']:
                writer.writerow([case['radius'], case['weights'], case['leader'],
                                 case['limiting_rival'], decimal(case['nominal_gap']),
                                 decimal(case['zero_lead']), decimal(d['margin']),
                                 'inf' if d['cost'] is None else d['cost'],
                                 decimal(d['cheaper_upper']), decimal(d.get('lead'))])
            print(case['radius'], case['weights'], 'costs',
                  [d['cost'] for d in case['decisions']])


if __name__ == '__main__':
    main()
