"""Independent D05 audit. Only the local tables in raw.jsonl enter the optimization."""

import hashlib
import json
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
INPUT = HERE.parent / "runs" / "D05" / "raw.jsonl"


def save_output(path, value, encoding):
    if path.exists():
        if path.read_text(encoding=encoding)!=value:
            raise ValueError("Existing output differs. Use a fresh extraction directory.")
        return
    with path.open("x",encoding=encoding) as f:
        f.write(value)

def local_tables(files, rivals):
    """Check key coverage and monotonicity. Scale each margin column to exact integers."""
    options = []
    for f in files:
        n = len(f["iv"])
        keys = {k for b in range(n + 1) for k in combinations(range(n), b)}
        tab = {tuple(k): tuple(map(Q, values)) for k, values in f["table"]}
        assert len(f["table"]) == len(tab) and set(tab) == keys
        assert all(len(v) == rivals for v in tab.values())
        assert tab[tuple(range(n))] == tuple(map(Q, f["base"]))
        for k in tab:
            for i in k:
                sub = tuple(x for x in k if x != i)
                assert all(a <= b for a, b in zip(tab[sub], tab[k]))
        options.append(tab)
    scales = [lcm(*(v[j].denominator for t in options for v in t.values()))
              for j in range(rivals)]
    true = [{k: tuple(v[j].numerator * (scales[j] // v[j].denominator)
                       for j in range(rivals))
             for k, v in t.items()} for t in options]
    additive = [{k: tuple(t[()][j] + sum(t[(i,)][j] - t[()][j] for i in k)
                          for j in range(rivals)) for k in t} for t in true]
    return true, additive, [v * len(files) for v in scales]


def max_by_cost(tables, column):
    """Exact single-rival optimum for each exact total cost, keeping a maximizing witness."""
    frontier = {0: (0, ())}
    for t in tables:
        new = {}
        for old, (val, sets) in frontier.items():
            for key, vec in t.items():
                cost = old + len(key)
                cand = val + vec[column]
                if cost not in new or cand > new[cost][0]:
                    new[cost] = cand, sets + (key,)
        frontier = new
    assert all(frontier[i][0] <= frontier[i + 1][0] for i in range(len(frontier) - 1))
    return frontier


def total(tables, locks):
    assert len(tables) == len(locks)
    return tuple(map(sum, zip(*(t[tuple(k)] for t, k in zip(tables, locks)))))


def enumerate_budget(tables, exact, budget, pivot):
    """All sets at this budget that pass a strict rival, pruning with its exact suffix."""
    order = sorted(range(len(tables)), key=lambda f:
                   max(v[pivot] for v in tables[f].values()) - tables[f][()][pivot], reverse=True)
    tails = [{0: 0}]
    for f in reversed(order):
        row = {}
        for k, v in tables[f].items():
            for b, m in tails[-1].items():
                cost, score = b + len(k), m + v[pivot]
                if cost <= budget and (cost not in row or score > row[cost]):
                    row[cost] = score
        tails.append(row)
    tails.reverse()
    capacity = [sum(max(map(len, tables[f])) for f in order[pos:])
                for pos in range(len(order) + 1)]
    locked = [()] * len(tables)
    stat = Counter(visited=0, pruned_sets=0, passed_pivot=0, passed_all=0,
                   also_passed_true=0, failed_true=0)
    true_failures = Counter()
    witnesses = {}
    solutions = []

    def visit(pos, left, score):
        stat["visited"] += 1
        if left > capacity[pos]:
            return
        if score + tails[pos][left] <= 0:
            stat["pruned_sets"] += comb(capacity[pos], left)
            return
        if pos == len(order):
            assert left == 0
            stat["passed_pivot"] += 1
            val = total(tables, locked)
            assert val[pivot] == score
            if min(val) <= 0:
                return
            stat["passed_all"] += 1
            solutions.append(tuple(locked))
            actual = total(exact, locked)
            kind = "also_passed_true" if min(actual) > 0 else "failed_true"
            stat[kind] += 1
            true_failures.update(j for j, v in enumerate(actual) if v <= 0)
            witnesses.setdefault(kind, tuple(locked))
            return
        f = order[pos]
        for key, vec in tables[f].items():
            if len(key) <= left:
                locked[f] = key
                visit(pos + 1, left - len(key), score + vec[pivot])

    visit(0, budget, 0)
    count = comb(capacity[0], budget)
    assert stat["passed_pivot"] + stat["pruned_sets"] == count
    assert len(set(solutions)) == len(solutions) == stat["passed_all"]
    return {**stat, "budget": budget, "total_sets": count,
            "fails_by_rival": dict(true_failures)}, witnesses, solutions


def main():
    payload = INPUT.read_bytes()
    filtered = [r for r in map(json.loads, payload.decode("utf-8-sig").splitlines())
                if r["trim"] is True and r["pct"] == 20]
    assert len(filtered) == 1
    raw, = filtered
    files = raw["files"]
    assert len(files) == len({f["case"] for f in files}) == 25
    rivals = raw["order"][1:]
    assert len(rivals) == 5
    exact, additive, denominator = local_tables(files, len(rivals))
    event_count = sum(len(f["iv"]) for f in files)

    def values(nums):
        return [str(Q(x, d)) for x, d in zip(nums, denominator)]

    def report_locks(locks):
        return {"keys": locks, "events": [[files[i]["case"], j, files[i]["iv"][j]]
                                          for i, k in enumerate(locks) for j in k],
                "actual": values(total(exact, locks)),
                "additive": values(total(additive, locks))}

    result = {"input": "runs/D05/raw.jsonl", "trim": True, "pct": 20,
              "sha256": hashlib.sha256(payload).hexdigest(), "order": raw["order"],
              "files": len(files), "events": event_count, "local_options": sum(map(len, exact)),
              "unlocked": values(total(exact, [()] * len(files))),
              "all_locked": values(total(exact, [tuple(range(len(f["iv"]))) for f in files]))}
    solutions_by_method = []
    for model, tables in (("exact", exact), ("singleton_additive", additive)):
        individual = []
        proofs = {}
        for j, name in enumerate(rivals):
            curve = max_by_cost(tables, j)
            cost = min(k for k in curve if curve[k][0] > 0)
            individual.append(cost)
            proofs[name] = {"first_positive_budget": cost, "maxima_through_first_positive": [
                str(Q(curve[k][0], denominator[j])) for k in range(cost + 1)],
                "first_positive_keys": curve[cost][1]}
            if cost:
                proofs[name]["last_nonpositive_keys"] = curve[cost - 1][1]
            for b in range(max(0, cost - 1), cost + 1):
                assert total(tables, curve[b][1])[j] == curve[b][0]
        pivot = individual.index(max(individual))
        print(model, "individual minima", individual)
        attempts = []
        for budget in range(max(individual), event_count + 1):
            count, witnesses, solutions = enumerate_budget(tables, exact, budget, pivot)
            print(model, count)
            attempts.append(count)
            if witnesses:
                break
        assert witnesses
        solutions_by_method.append(set(solutions))
        def worst(locks, which):
            return min(Q(v, d) for v, d in zip(total(which, locks), denominator))
        best = max(worst(locks, tables) for locks in solutions)
        maximin = [locks for locks in solutions if worst(locks, tables) == best]
        print(model, "best worst-case gap", float(best), "tied", len(maximin),
              "true worst gap", float(worst(maximin[0], exact)))
        result[model] = {"single_rival": proofs, "pivot": rivals[pivot],
                         "individual": individual, "budgets_checked": attempts,
                         "min_budget": budget,
                         "maximin_examples": [report_locks(v) for v in maximin],
                         "our_examples": {k: report_locks(v) for k, v in witnesses.items()}}

    exact_sets, add_sets = solutions_by_method
    result["overlap_optima"] = len(exact_sets & add_sets)
    def elements(locks):
        return {(i, j) for i, subset in enumerate(locks) for j in subset}
    shared = set.intersection(*(elements(locks) for locks in exact_sets))
    result["in_every_exact_minimum"] = [[files[i]["case"], j] for i, j in sorted(shared)]
    print("shared events", sorted(shared))
    for key in ("exact", "singleton_additive"):
        for item in result[key]["maximin_examples"]:
            errors = {i: values(tuple(x - y for x, y in zip(exact[i][k], additive[i][k])))
                      for i, k in enumerate(item["keys"]) if len(k) >= 2}
            item["non_singleton_residuals"] = errors
            assert all(Q(x) - Q(y) == sum(Q(r[j]) for r in errors.values())
                       for j, (x, y) in enumerate(zip(item["actual"], item["additive"])))
    out = ["index_pairs_file_event\texact_ok\tadditive_ok\texact_min\tadditive_min"]
    for locks in sorted(exact_sets | add_sets):
        a, b = worst(locks, exact), worst(locks, additive)
        key = " ".join(f"{i}.{j}" for i, j in sorted(elements(locks)))
        out.append(f"{key}\t{int(a>0)}\t{int(b>0)}\t{float(a):.15g}\t{float(b):.15g}")
    save_output(HERE / "macro_check_sets.tsv","\n".join(out) + "\n", encoding="utf-8")

    # No recorded solution or summary is used as an input to either optimization.
    assert list(map(Q, result["unlocked"])) == list(map(Q, raw["exact"]))
    assert list(map(Q, result["all_locked"])) == list(map(Q, raw["base"]))
    assert result["exact"]["individual"] == raw["individual"]
    for claim, model, tables in (("cert", "exact", exact),
                                  ("surrogate", "singleton_additive", additive)):
        locks = raw[claim]["locks"]
        assert tuple(map(tuple, locks)) in (exact_sets if claim == "cert" else add_sets)
        assert sum(map(len, locks)) == result[model]["min_budget"] == raw[claim]["k"]
        assert min(total(tables, locks)) > 0
        result[claim + "_reported"] = report_locks(locks)
    assert list(map(Q, result["cert_reported"]["actual"])) == list(map(Q, raw["after"]))
    assert (min(map(Q, result["surrogate_reported"]["actual"])) > 0) == raw["surcheck"]
    for name in ("unlocked", "all_locked", "cert_reported", "surrogate_reported"):
        v = result[name]
        print(name, [float(Q(x)) for x in (v if isinstance(v, list) else v["actual"])])
    save_output(HERE / "macro_check.json",json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
