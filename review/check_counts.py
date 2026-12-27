"""Independent audit of the trimmed NAB 20% repair counts, Python 3.10+.

Run python -I -S -B review/check_counts.py from a fresh extraction.
Recomputes counts from its local rational gap tables only. Does not import
author code, enumerate raw score rankings, or rerun detector training.
The published catalogue is read only AFTER computing every statistic.
All pass/fail and optimization comparisons use exact integers.
"""
from collections import Counter
import csv
from fractions import Fraction
from functools import cache
from hashlib import sha256
import json
from math import lcm
from pathlib import Path
from statistics import median

if not __debug__:
    raise SystemExit("Enable Python assertions for this audit.")
here = Path(__file__).resolve().parent
public = here.parent
raw = public / "runs" / "D05" / "raw.jsonl"
catalogue = public / "reversal-catalog.csv"
panel, = [x for x in map(json.loads, raw.read_bytes().splitlines())
          if x["trim"] and x["pct"] == 20]
events = [len(f["iv"]) for f in panel["files"]]
D = len(events)
R = len(panel["order"]) - 1
K = 11
unlocked = sum(events) - K
prune_column = panel["order"].index("numenta") - 1
assert (D, R, unlocked) == (25, 5, 42)


def mask(ids):
    return sum(1 << i for i in ids)


tables = [{mask(ids): tuple(map(Fraction, values)) for ids, values in f["table"]}
          for f in panel["files"]]
scale = lcm(*(v.denominator for d in tables for row in d.values() for v in row))
exact = [{s: tuple(v.numerator * (scale // v.denominator) for v in row)
          for s, row in d.items()} for d in tables]
for m, d in zip(events, exact):
    assert set(d) == set(range(1 << m))
    for s, row in d.items():
        assert len(row) == R
        for i in range(m):
            assert all(a <= b for a, b in zip(row, d[s | (1 << i)]))


def proxy(d, s, j):
    base = d[0][j]
    return base + sum(d[1 << i][j] - base for i in range(s.bit_length()) if s >> i & 1)


additive = [{s: tuple(proxy(d, s, j) for j in range(R)) for s in d} for d in exact]


def enumerate_passes(model):
    # A nonpositive *upper* bound for one rival excludes a whole subtree.
    # Only joint passes against all rivals are retained at a leaf.
    @cache
    def upper(t, budget):
        if t == D:
            return 0
        return max(row[prune_column] + upper(t + 1, budget - s.bit_count())
                   for s, row in model[t].items() if s.bit_count() <= budget)

    def walk(t, budget, value, locks):
        if value + upper(t, budget) <= 0:
            return
        if t == D:
            if budget == 0 and all(sum(model[i][s][j] for i, s in enumerate(locks)) > 0
                                   for j in range(R)):
                yield locks
            return
        for s, row in model[t].items():
            if s.bit_count() <= budget:
                yield from walk(t + 1, budget - s.bit_count(),
                                value + row[prune_column], locks + (s,))

    return set(walk(0, K, 0, ())), upper(0, K - 1)


@cache
def local(t, s, j):
    # k extra forced nominal events leave at most m_t - |s| - k changes.
    # Conversely, any completion with that cap has at least k spare nominal
    # events, so choosing any k of them represents the same completion.
    return [min(row[j] for r, row in exact[t].items()
                if (r & s) == s and r.bit_count() == count)
            for count in range(s.bit_count(), events[t] + 1)]


def convolve(a, b):
    c = [(D + 1) * scale] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if x + y < c[i + j]:
                c[i + j] = x + y
    return c


def prefix(rows):
    values = [[0]]
    for row in rows:
        values.append(convolve(values[-1], row))
    return values


def profiles(locks):
    for j in range(R):
        rows = [local(t, s, j) for t, s in enumerate(locks)]
        yield j, prefix(rows), prefix(rows[::-1])[::-1]


def attainable_at_most(left, middle, right, spare):
    # Nonpositive sum at exactly 'spare' additional forced nominal events?
    for i in range(min(spare + 1, len(left))):
        lo = max(0, spare - i - len(right) + 1)
        hi = min(spare - i + 1, len(middle))
        for h in range(lo, hi):
            if left[i] + middle[h] + right[spare - i - h] <= 0:
                return True
    return False


def inspect(locks):
    danger = list(profiles(locks))
    spare = max(k for _, left, _ in danger for k, x in enumerate(left[-1]) if x <= 0)
    first = unlocked - spare
    leads = [Fraction(min(left[-1][k] for _,left,_ in danger),D*scale)
             for k in (spare+1,spare,0)]
    assert leads[0]>0>leads[1]>=leads[2]
    danger = [(j,l,r) for j,l,r in danger if l[-1][0]<=0]
    full_ids,short_ids=[],[]
    for t, s in enumerate(locks):
        for i in range(events[t]):
            if s >> i & 1:
                continue
            full = short = True
            for j, left, right in danger:
                row = local(t, s | (1 << i), j)
                if left[t][0] + right[t+1][0] + row[0] <= 0:
                    full = False
                    # The new lock pays for one of 'spare' forced nominals.
                    if spare == 0 or attainable_at_most(left[t], row, right[t+1], spare - 1):
                        short = False
                        break
            if full:full_ids.append([t,i])
            if short:short_ids.append([t,i])
    details[key(locks)]=(short_ids,full_ids,leads)
    return first,len(short_ids),len(full_ids)


def key(locks):
    return " ".join(f"{t}.{i}" for t, s in enumerate(locks)
                    for i in range(events[t]) if s >> i & 1)


true_plans, upper_ten = enumerate_passes(exact)
proxy_plans, _ = enumerate_passes(additive)
assert upper_ten <= 0 and true_plans
bad = proxy_plans - true_plans
details = {}
results = {key(s): inspect(s) for s in bad}
assert len(results) == len(bad)
failure, short, full = zip(*results.values())
chosen = tuple(mask(ids) for ids in panel["surrogate"]["locks"])
out = {
    "input": "runs/D05/raw.jsonl, trim=true, pct=20",
    "input_sha256": sha256(raw.read_bytes()).hexdigest(),
    "scope": "Exact from supplied local rational tables. No raw scores or detector refits.",
    "files": D,
    "events": sum(events),
    "budget": K,
    "best_numenta_lead_at_most_10": str(Fraction(upper_ten, D * scale)),
    "exact_passes": len(true_plans),
    "additive_passes": len(proxy_plans),
    "both_pass": len(true_plans & proxy_plans),
    "exact_only": len(true_plans - proxy_plans),
    "false_passes": len(bad),
    "minimum_changes_histogram": dict(sorted(Counter(failure).items())),
    "minimum_changes_median": median(failure),
    "additions_tested": len(bad) * unlocked,
    "additions_blocking_all_shortest": sum(short),
    "additions_safe_globally": sum(full),
    "plans_with_a_shortest_only_repair": sum(x > y for x, y in zip(short, full)),
    "global_repairs_per_plan_min_med_max": [min(full), median(full), max(full)],
    "chosen_plan_first_failure_short_repairs_global_repairs": results[key(chosen)]
}
# Only now compare each row to the release. No saved count enters the solver.
with catalogue.open(encoding="utf-8", newline="") as f:
    rows = list(csv.DictReader(f))
saved = {r["key"]: (int(r["fewest_changes"]), int(r["choices_blocking_all_shortest"]),
                    int(r["successful_choices"])) for r in rows}
assert len(saved) == len(rows) and results == saved
before=json.loads((public/'runs/F01/sets.json').read_bytes())
events_by_key=json.loads((public/'runs/H02/sets.json').read_bytes())
assert len(before)==len(true_plans|proxy_plans)
assert set(r['key'] for r in before)=={key(s) for s in true_plans|proxy_plans}
assert {r['key'] for r in before if r['additive']}=={key(s) for s in proxy_plans}
assert set(events_by_key)==set(details)
for rec in before:
    k=rec['key']
    if k not in details:
        assert rec['b'] is None
        continue
    short_ids,full_ids,leads=details[k]
    assert leads==[Fraction(rec[n]) for n in ('previous','first','unrestricted')],k
    q=events_by_key[k]
    assert rec['b']==q['b']==results[k][0]
    assert sorted(q['I'])==short_ids and sorted(q['R'])==full_ids
out['rational_first_previous_unrestricted_leads_checked']=len(details)*3
out['addition_id_lists_checked']=len(details)*2
assert (len(true_plans),len(proxy_plans),len(bad))==(14,1052,1039)
assert (min(failure),median(failure),max(failure))==(35,37,42)
assert out["plans_with_a_shortest_only_repair"]==997 and out["additions_tested"]==43638
out["catalogue_rows_matched_after_calculation"] = len(rows)
out["audit_script_sha256"] = sha256(Path(__file__).read_bytes()).hexdigest()
print(json.dumps(out, indent=2))

