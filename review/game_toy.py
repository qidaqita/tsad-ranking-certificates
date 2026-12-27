"""Small exact AUROC games. Run python -I -S -B review/game_toy.py > result.json.

No project imports or data files. Zero-based half-open windows. One challenger.
Values reported for a game are equal-file means. DP internals are sums.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product, permutations
import json


FILES = {
    "A": ([(2, 5)], list(range(1, 7)), [2, 3, 4, 1, 5, 6]),
    "B": ([(0, 3), (4, 7), (8, 11)], [10, 4, 8, 11, 2, 7, 9, 5, 3, 6, 1],
          [8, 5, 1, 11, 7, 9, 4, 10, 3, 2, 6]),
    "C": ([(0, 3), (4, 7), (9, 12)], list(range(1, 13)), [2, 3, 4, 10, 9, 5, 12, 6, 7, 8, 1, 11]),
    "D": ([(0, 3), (4, 7)], [0, 1, 1, 2, 3, 4, 4], [1]*7),
}
events, winner, rival = FILES["C"]
FILES["R"] = ([(12-u, 12-l) for l, u in reversed(events)], winner[::-1], rival[::-1])


def require(test, context):
    if not test:
        raise ValueError(context)


def auc(scores, pos, neg):
    twice = sum(2*(scores[i] > scores[j]) + (scores[i] == scores[j]) for i in pos for j in neg)
    return F(twice, 2*len(pos)*len(neg))


@lru_cache(None)
def raw(key):
    original, x, y = FILES[key]
    n = len(x)
    choices = []
    for l, u in original:
        d = 2*(u-l)//5
        choices.append([(a, b) for a in range(max(0, l-d), l+d+1)
                        for b in range(u-d, min(n, u+d)+1) if a < b])
    out = []
    for windows in product(*choices):
        if any(u >= l for (_, u), (l, _) in zip(windows, windows[1:])):
            continue
        pos = {i for l, u in windows for i in range(l, u)}
        neg = set(range(n))-pos
        if not pos or not neg:
            continue
        changes = sum(1 << i for i, w in enumerate(windows) if w != original[i])
        out.append((changes, auc(x, pos, neg)-auc(y, pos, neg), windows))
    return out


@lru_cache(None)
def profiles(key):
    m = len(FILES[key][0])
    all_bits = (1 << m)-1
    locked = [min(g for change, g, _ in raw(key) if not change & s) for s in range(1 << m)]
    curves = []
    for s in range(1 << m):
        row = []
        for t in range(m-s.bit_count()+1):
            v = min(locked[all_bits ^ u] for u in range(1 << m)
                    if not u & s and u.bit_count() <= t)
            direct = min(g for change, g, _ in raw(key)
                         if not change & s and change.bit_count() <= t)
            require(v == direct, (key, s, t))
            row.append(v)
        curves.append(row)
    return curves


@lru_cache(None)
def upper(order, b, h):
    if not order:
        return F(0)
    return max(min(g + upper(order[1:], b-s.bit_count(), h-t)
                   for t, g in enumerate(curve[:h+1]))
               for s, curve in enumerate(profiles(order[0])) if s.bit_count() <= b)


def bits(mask, m):
    return [k for k in range(m) if mask >> k & 1]


def audit(names, focus_b, focus_h):
    # Direct enumeration of complete, jointly labelled files. Reduce only
    # after evaluating the complete joint AUROC gap, indexed by actual changes.
    widths = [len(FILES[k][0]) for k in names]
    m = sum(widths)
    n = len(names)
    support = {}
    count = 0
    for rows in product(*(raw(k) for k in names)):
        count += 1
        mask = sum(r[0] << sum(widths[:i]) for i, r in enumerate(rows))
        value = sum(r[1] for r in rows)/n
        if mask not in support or value < support[mask][0]:
            support[mask] = (value, [r[2] for r in rows])
    require(support[0][0] > 0, "nominal winner")
    static = {}
    witnesses = []
    for s in range(1 << m):
        eligible = sorted((gap, mask, windows) for mask, (gap, windows) in support.items()
                          if not s & mask)
        for h in range(m+2):
            gap, mask, windows = next(v for v in eligible if v[1].bit_count() <= h)
            for b in range(s.bit_count(), m+2):
                static[b, h] = max(static.get((b, h), F(-2)), gap)
            if s.bit_count() <= focus_b and h == focus_h:
                witnesses.append(dict(fixed=bits(s, m), moved=bits(mask, m), gap=gap, windows=windows))
    orders = ["".join(order) for order in permutations(names)]
    loose = wrong_sign = 0
    for (b, h), optimum in static.items():
        u = [upper(order, b, h)/n for order in orders]
        require(optimum <= min(u), (names, b, h, "upper bound failed"))
        if h <= 1 or b == 0 or h >= m or b >= m:
            require(optimum == min(u) == max(u), ("boundary", names, b, h))
        if min(u) > optimum:
            loose += 1
        if optimum <= 0 < min(u):
            wrong_sign += 1
    focus = {order: upper(order, focus_b, focus_h)/n for order in orders}
    return dict(names=names, complete_labelings=count, budgets=len(static), orders=len(orders),
                orders_times_budgets=len(static)*len(orders), strict_min_order_bound=loose,
                static_nonpositive_but_all_upper_positive=wrong_sign,
                nominal=support[0][0], b=focus_b, h=focus_h, static=static[focus_b, focus_h],
                upper=focus, witnesses=witnesses)


def main():
    output = dict(radius="2/5", files={}, games=[])
    for k, (iv, x, y) in FILES.items():
        output["files"][k] = dict(original=iv, winner=x, rival=y, feasible=len(raw(k)),
                                  curves_by_lock_mask=profiles(k))
    for names, b, h in [("AB", 1, 2), ("CR", 2, 2), ("AD", 1, 2), ("ABC", 2, 2)]:
        game = audit(names, b, h)
        if names == "AB":
            require(game["upper"] == {"AB": F(5, 126), "BA": F(-1, 63)}
                    and game["static"] == F(-1, 63), "order example")
        if names == "CR":
            require(game["upper"] == {"CR": F(43, 1890), "RC": F(43, 1890)}
                    and game["static"] == F(-1, 54), "all orders example")
        output["games"].append(game)
    print(json.dumps(output, default=str, indent=2))


if __name__ == "__main__":
    main()
