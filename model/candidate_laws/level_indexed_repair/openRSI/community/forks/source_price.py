"""Read the one-door prediction in the 13-worker release with the feeder still attached."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

P = run_path(str(Path(__file__).with_name("price.py")))
S = run_path(str(P["LAW"] / "openRSI/community/forks/source/read.py"))
for words, peers, doors, purchases in S["captures"]():
    rates = S["bought"](words, peers, doors, purchases)
    leaf, arm = rates[37], S["arm"]
    assert leaf == arm()
    r33 = arm(rates[0], rates[96])
    r38 = arm(rates[35], leaf)
    r56 = 3 - 1 / rates[35] - leaf
    r129 = 3 - 1 / rates[96]
    r64 = 3 - 1 / r129 - leaf
    panels = {
        38: (rates[35], leaf, r33),
        33: (rates[96], r38, rates[0]),
        35: (r56, arm(r33, leaf), leaf),
        129: (r64, leaf, arm(arm(rates[0], r38))),
    }
    atlas = S["catalogue"](words, peers, *S["funding"](words, peers))
    total = sum(atlas.values())
    for center, r in panels.items():
        assert all(F(1, 3) <= x < F(1, 2) for x in r)
        prediction = [(1 - x) / (3 - sum(r)) for x in r]
        minors = S["volumes"](r)
        i = S["CORE"].index(center)
        counts = Counter()
        singles = [0, 0, 0]
        tests = [(S["CORE"].index(v), S["D"][v].index(center)) for v in S["D"][center]]
        for key, w in atlas.items():
            counts[key[i]] += w
            for j, (idx, d) in enumerate(tests):
                if key[i] == j or key[idx] == d:
                    singles[j] += w
        p = [F(counts[d], total) for d in range(3)]
        v, q = minors[-1], sum(minors[3:6])
        assert p == prediction
        other = {38: 37, 33: 0, 35: 100, 129: 134}[center]
        a = 1 - r[S["D"][center].index(other)]
        u = (v - 1 + 2 * a - (3 * a - 2) * (1 + 2 * v - q) / (3 * a)) / (2 * a * a)
        assert u == 1 / (3 - sum(r))
        rates_seen = [F(x, total) for x in singles]
        assert tuple(rates_seen) == minors[:3]
        assert P["recover"](rates_seen) == (tuple(p), u)
        assert u * a == p[S["D"][center].index(other)]
        alpha = u * (2 + v - q) / 2
        beta = u * u * (1 + 2 * v - q) / 3
        assert all(t * t * t - t * t + alpha * t == beta for t in p)
        assert sum(p) == 1 and sum(t * t for t in p) == 1 - 2 * alpha
        area, d = P["area"](q, v)
        print(center, [counts[j] for j in range(3)], "n", total, "u,V,Q", u, v, q)
        P["show"]("H", P["entropy"](p))
        P["show"]("A", area)
        P["show"]("Constant u gain", P["gain"](p, u, d))
        if center == 33:
            for worker in (0, 96):
                a = 1 - rates[worker]
                P["show"](
                    "Fixed branch " + str(worker),
                    P["gain"](p, u, d, (2 - 3 * a) / (6 * a**3)),
                )
