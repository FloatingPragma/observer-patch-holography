"""Infer the 40 weights, then forecast the reserved questions."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
ORIENT = R["ORIENT"]
J = ORIENT["J"]
V = ORIENT["SPLITS"]
solve = run_path(str(HERE.parent / "splits/check.py"))["solve"]
sign = ORIENT["sign"]
ALL = range(8)


def reconstruct(views, observed, positive):
    rows = list(map(R["moments"], observed))
    m = {}
    for h in range(1, 8):
        system = [
            [sign(view[v, 0] & h) for v in V] + [row[h]]
            for view, row in zip(views, rows, strict=True)
        ]
        z = next(
            x for minor in combinations(system, 5) if (x := solve(minor)) is not None
        )
        for row in system:
            assert sum(a * b for a, b in zip(row[:-1], z, strict=True)) == row[-1]
        for v, w in zip(V, z, strict=True):
            m[v, h] = w
    mu = R["moments"](positive)
    f = R["invert"]([mu[h] - sum(m[v, h & ~v] for v in V if h & ~v) for h in ALL])
    assert set(f) <= set(V)
    for v in V:
        m[v, 0] = f.get(v, F())
    weights = Counter()
    for v, x in product(V, ALL):
        mass = sum(sign(h & x) * m[v, h] for h in ALL) / 8
        assert mass >= 0
        if mass:
            weights[v, x] = mass
    assert weights.total() == 1
    return weights


def trial(table, meter):
    views = []
    for s, k in ORIENT["KEEP"]:
        p = ORIENT["ORDER"][k]
        view = {
            (v, x): ORIENT["undo"](table[s, v, ORIENT["send"](x, p)], p)
            for v, x in product(V, ALL)
        }
        assert all(view[v, x] == x ^ view[v, 0] for v, x in view)
        views.append(view)
    pools = J["pools"]()
    held = set(ORIENT["SETTINGS"]) - {s for s, k in ORIENT["KEEP"] if k == 0}
    assert len(held) == 21 and {"S0", "S1", "G010"} <= held
    scores = {}
    for label, source in pools.items():
        for opposite, pool in enumerate((source, J["SRC"]["opposite"](source))):
            copies = [Counter(view[t] for t in pool) for view in views]
            answers = R["panel"](meter, pool)
            fit = reconstruct(views, copies, answers[0])
            for s in held:
                forecast = Counter()
                for (v, x), p in fit.items():
                    forecast[table[s, v, x]] += p * len(pool)
                observed = Counter(table[s, v, x] for v, x in pool)
                assert forecast == observed
                scores[label, opposite, s] = sum(
                    n for y, n in forecast.items() if sign(y) > 0
                )
            assert fit == Counter(
                {t: F(n, len(pool)) for t, n in Counter(pool).items()}
            )
    for v, x in product(V, ALL):
        rows = [Counter([view[v, x]]) for view in views]
        assert reconstruct(views, rows, Counter([meter[v, x, 0]])) == {(v, x): 1}
    a, b = "slow0", "slow1"
    assert R["panel"](meter, pools[a]) == R["panel"](meter, pools[b])
    assert [(scores[a, 0, s], scores[b, 0, s]) for s in ("S0", "S1", "G010")] == [
        (8, 8),
        (24, 24),
        (8, 16),
    ]
    return len(scores)


def check():
    archive = J["SRC"]["archive"]
    first = J["SRC"]["A"]["archive"]()
    gates = archive(HERE.parent / "books.json.gz", ORIENT["V"]["DIGEST"])
    copies = archive(HERE / "books.json.gz", R["DIGEST"])
    count = 0
    for lab, gate, saved in zip(first, gates, copies, strict=True):
        table = ORIENT["read"](lab, gate)
        meter, _ = R["read"](lab, saved)
        count += trial(table, meter)
    assert count == 1260
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
