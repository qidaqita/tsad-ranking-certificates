"""Recompute the eight NAB table rows from archived ranks and event windows.

At the extracted root run python -I -S -B review/nab_table_replay.py.
Requires the standard library only. Writes JSON to stdout, no files.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import accumulate, chain
from pathlib import Path
import json
import random


# Printed columns in display order. They are used only for the final comparison.
PRINTED = """Trimmed 5 +0.013032 +0.019157 +0.026069 0 0
Trimmed 10 -0.012873 +0.003786 +0.020820 0 0
Trimmed 20 -0.096059 -0.047844 -0.013614 11 0
Trimmed 40 -0.305297 -0.166682 -0.060209 25 0
All 5 +0.002962 +0.008439 +0.017813 0 0
All 10 -0.033717 -0.015988 +0.000275 6 0
All 20 -0.107971 -0.059617 -0.034553 17 0
All 40 -0.295593 -0.151186 -0.076011 27 20"""


def require(ok, diagnostic):
    if not ok:
        raise ValueError(diagnostic)


def doubled_ranks(values):
    count = 0
    lookup = {}
    for value, width in sorted(Counter(values).items()):
        lookup[value] = 2*count+width+1
        count += width
    return [lookup[v] for v in values]


def prefixes(rows):
    return list(accumulate(rows, initial=0))


def prepare(source, trim):
    models = source["models"]
    data = []
    nominal = {m: F() for m in models}
    for f in source["files"]:
        cut = min(f["n"]*15//100, 750) if trim else 0
        n = f["n"]-cut
        events = [(a-cut, b-cut) for a, b in f["iv"]]
        require(all(0 <= a < b <= n and (not i or events[i-1][1] < a)
                    for i, (a, b) in enumerate(events)), f["case"])
        p = sum(b-a for a, b in events)
        rank = {}
        for m, x in zip(models, f["ranks"], strict=True):
            require(len(x) == f["n"] and x == doubled_ranks(x), (f["case"], m))
            rank[m] = doubled_ranks(x[cut:])
            pos_sum = sum(sum(rank[m][a:b]) for a, b in events)
            nominal[m] += F(pos_sum-p*(p+1), 2*p*(n-p))
        data.append((f["case"], n, events, rank))
    order = sorted(models, key=nominal.get, reverse=True)
    leader = order[0]
    require(nominal[leader] > nominal[order[1]] and len(models) == 6, "nominal winner")
    require(len(data) == 25 and sum(len(e) for _, _, e, _ in data) == 53, "panel")
    for i, (name, n, events, rank) in enumerate(data):
        H = [prefixes(a-b for a, b in zip(rank[leader], rank[m])) for m in order[1:]]
        require(all(h[-1] == 0 for h in H), "rank balance")
        data[i] = (name, n, events, H)
    return order, data


def bands(events, pct, n):
    out = []
    for a, b in events:
        d = pct*(b-a)//100
        lo, s, e, hi = max(a-d, 0), a+d, b-d, min(b+d, n)
        require(lo <= s < e <= hi, "nonempty core required")
        out.append((lo, s, e, hi))
    return out


def combine(left, right):
    if len(left) > len(right):
        left, right = right, left
    out = [10**30]*(len(left)+len(right)-1)
    for i, x in enumerate(left):
        for j, y in enumerate(right, i):
            if x+y < out[j]:
                out[j] = x+y
    return out


def gap(num, p, n):
    require(0 < p < n, "two classes")
    return F(num, 2*p*(n-p))


def extrema(h, windows, domains):
    n = len(h)-1
    cores, envelope = set(), set()
    for lo, s, e, hi in domains:
        cores.update(range(s, e))
        envelope.update(range(lo, hi))
    base = sum(h[i+1]-h[i] for i in cores)
    optional = sorted(h[i+1]-h[i] for i in envelope-cores)
    free = min(gap(v, p, n) for p, v in enumerate(accumulate(optional, initial=base), len(cores))
               if p < n)
    # A block is an optional positive suffix on one core and an optional
    # prefix on its successor. Preserve a negative point between these runs.
    lo, s, _, _ = domains[0]
    costs = [h[s]-h[s-k] for k in range(s-lo+1)]
    for (_, _, e, hi), (lo, s, _, _) in zip(domains, domains[1:]):
        left = [h[e+k]-h[e] for k in range(hi-e+1)]
        right = [h[s]-h[s-k] for k in range(s-lo+1)]
        block = combine(left, right)[:s-e]
        require(block, "impossible spacing")
        costs = combine(costs, block)
    _, _, e, hi = domains[-1]
    costs = combine(costs, [h[e+k]-h[e] for k in range(hi-e+1)])
    exact = min(gap(base+v, p, n) for p, v in enumerate(costs, len(cores)) if p < n)
    # All windows in this particular file share one integer shift.
    lower = max(max(lo-a, e-b) for (a, b), (lo, s, e, hi) in zip(windows, domains))
    upper = min(min(s-a, hi-b) for (a, b), (lo, s, e, hi) in zip(windows, domains))
    count = sum(b-a for a, b in windows)
    shift = min(gap(sum(h[b+k]-h[a+k] for a, b in windows), count, n)
                for k in range(lower, upper+1))
    require(free <= exact <= shift, "domain nesting")
    return free, exact, shift


def check_witness(h, endpoints, ranges, expected):
    x = tuple(chain.from_iterable(endpoints))
    require(all(lo <= t <= hi for t, (lo, hi) in zip(x, ranges, strict=True))
            and all(a < b for a, b in zip(x, x[1:])), "witness endpoints")
    p = sum(b-a for a, b in endpoints)
    require(gap(sum(h[b]-h[a] for a, b in endpoints), p, len(h)-1) == expected, "witness gap")


def check_row(row, order, data, rng):
    pct = row["pct"]
    require(row["order"] == order, "order")
    count = len(data)
    sums = [[F() for _ in range(5)] for _ in range(3)]
    sample = [[F() for _ in range(5)] for _ in range(500)]
    rejects = 0
    cert = row["cert"]
    fixed = [F() for _ in range(5)]
    for (name, n, iv, contrasts), f, locks in zip(data, row["files"], cert["locks"], strict=True):
        require((name, n, iv) == (f["case"], f["n"], list(map(tuple, f["iv"]))), "alignment")
        domains = bands(iv, pct, n)
        ranges = [r for lo, s, e, hi in domains for r in ((lo, s), (e, hi))]
        table = {tuple(mask): list(map(F, vals)) for mask, vals in f["table"]}
        for j, h in enumerate(contrasts):
            vals = extrema(h, iv, domains)
            require(vals == (F(f["free"][j]), table[()][j], F(f["shift"][j])), (name, pct, j))
            check_witness(h, f["witnesses"][j], ranges, vals[1])
            for k, value in enumerate(vals):
                sums[k][j] += value
            fixed[j] += table[tuple(locks)][j]
        for draw in sample:
            while True:
                x = tuple(rng.randrange(lo, hi+1) for lo, hi in ranges)
                if all(a < b for a, b in zip(x, x[1:])) and x != (0, n):
                    break
                rejects += 1
            p = sum(x[1::2])-sum(x[::2])
            for j, h in enumerate(contrasts):
                draw[j] += gap(sum(h[b]-h[a] for a, b in zip(x[::2], x[1::2])), p, n)
    for key, col in zip(("free", "exact", "shift"), sums):
        require([x/count for x in col] == list(map(F, row[key])), (pct, key))
    require(sum(map(len, cert["locks"])) == cert["k"] and min(fixed) > 0 and
            [x/count for x in fixed] == list(map(F, row["after"])), "attaining plan")
    draws = [min(t)/count for t in sample]
    failures = sum(t <= 0 for t in draws)
    require(failures == row["random_nonwin"] and min(draws) == F(row["draw_min"]),
            ("draws", row["trim"], pct))
    return dict(gaps=[str(min(col)/count) for col in sums], cost=cert["k"], draws=failures,
                minimum_draw=str(min(draws)), rejected_file_tuples=rejects)


def main():
    source = json.loads(Path("runs/H01/ranks.json").read_bytes())
    rows = list(map(json.loads, Path("runs/D05/raw.jsonl").read_bytes().splitlines()))
    require([(r["trim"], r["pct"]) for r in rows] ==
            [(trim, p) for trim in (True, False) for p in (10, 5, 20, 40)], "stream order")
    rng = random.Random(83731)
    results = {}
    for row in rows:
        if row["pct"] == 10:
            order, data = prepare(source, row["trim"])
        label = "Trimmed" if row["trim"] else "All"
        results[f"{label} {row['pct']}"] = check_row(row, order, data, rng)
    printed = []
    for label in ("Trimmed", "All"):
        for pct in (5, 10, 20, 40):
            key = f"{label} {pct}"
            r = results[key]
            gaps = [f"{float(F(q)):+.6f}" for q in r["gaps"]]
            printed.append(" ".join([key, *gaps, str(r["cost"]), str(r["draws"])]))
    require(printed == PRINTED.splitlines(), "displayed values")
    print(json.dumps(dict(table=printed, seed=83731, accepted_file_tuples=8*25*500,
                          rejected_file_tuples=sum(r["rejected_file_tuples"] for r in results.values()),
                          cost_scope="attainment only; use check_proof.py for minimality",
                          records=results), indent=2))


if __name__ == "__main__":
    main()
