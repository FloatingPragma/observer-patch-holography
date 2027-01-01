"""Compare four settings at fixed B section. Use D only for a cross-check."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CP = run_path(str(HERE / "control.py"))
E = CP["E"]
AP = run_path(str(HERE.parent / "aperture/check.py"))
D = F(3, 55)
SETTINGS = {
    "base": (F(3), F(8, 3)),
    "four": (F(8, 3), F(3)),
    "nine": (F(31, 9), F(7, 3)),
    "interior": (F(127, 45), F(17, 6)),
}


def coefficients(words, w, doors, a, c):
    u = 2 - w
    groups = defaultdict(Counter)
    extended = defaultdict(Counter)
    m = Counter()
    pair = triple = 0
    for state in words:
        to = doors[1][state[1]]
        side = {u: "L", w: "R", 4: "E"}[to]
        m[side] += 1
        key = state[u], state[w]
        groups[key][side] += 1
        extended[(*key, state[3])][side] += 1
        if state[0] == doors[0].index(-1) and state[2] == doors[2].index(4):
            pair += 1
            triple += int(side == "E")
    n = len(words)
    assert F(pair, n) == 3 * D and F(triple, n) == D
    assert tuple(F(m[i], n) for i in "LER") == tuple(
        D * z for z in (c * (a - 1), a * c, a * (c - 1))
    )
    target = (D, 2 * (a - 1) * D, 2 * (c - 1) * D, 3 * (a - 1) * (c - 1) * D)
    for cells in (groups, extended):
        weights = Counter()
        for g in cells.values():
            assert len(set(g.values())) == 1
            weights["".join(sorted(g))] += F(g.total(), n)
        assert tuple(weights[k] for k in ("E", "EL", "ER", "ELR")) == target
    return tuple(m[k] for k in "LER"), target


def compare(tables):
    for name, (a, c) in SETTINGS.items():
        assert D * (3 * a * c - a - c) == 1
        assert tables[name][1][0] == D
    # Independent contrasts leave only constant entropies on the last three columns.
    x, y, z = (tables[k][1] for k in ("base", "four", "nine"))
    assert (x[1] - y[1]) * (x[2] - z[2]) != (x[2] - y[2]) * (x[1] - z[1])

    def bounds(k):
        hist, t = tables[k]
        lo, hi = AP["entropy"](hist)
        c = tuple(
            (t[1] + t[2]) * AP["log_bounds"](F(2))[i] + t[3] * AP["log_bounds"](F(3))[i]
            for i in (0, 1)
        )
        return (lo, hi), c

    for (lo, hi), (v, w), (small, large) in zip(
        bounds("base"),
        bounds("interior"),
        ((381223, 381224), (491472, 491473)),
        strict=True,
    ):
        assert small < 10**9 * (v - hi) <= 10**9 * (w - lo) < large
    # The entropy of a binary flag with success 4/7 equals that with 3/7.
    for cell in ("EL", "ER", "ELR"):
        assert (1 + F(len(cell) - 1, 7)) / len(cell) == F(3 if len(cell) == 3 else 4, 7)


def pure():
    # Enclose the derivative-free root by rational logarithm bounds.
    def h(x):
        def ln(y):
            shift = 0
            while y >= 2:
                y /= 2
                shift += 1
            return tuple(
                AP["log_bounds"](y)[j] + shift * AP["log_bounds"](F(2))[j]
                for j in (0, 1)
            )

        return tuple(x * ln(1 / x)[i] + (1 - x) * ln(1 / (1 - x))[i] for i in (0, 1))

    a, b = AP["log_bounds"](F(2))
    c, d = AP["log_bounds"](F(3))
    low, high = F(96657665, 10**8), F(96657666, 10**8)
    assert (
        h((1 + high) / 2)[1]
        < (5 * a - 3 * d) / 2
        < (5 * b - 3 * c) / 2
        < h((1 + low) / 2)[0]
    )
    assert F(25636, 100000) ** 2 < 1 - high**2 < 1 - low**2 < F(25638, 100000) ** 2


def main():
    raw = decompress((E["FOUR"] / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "264a80bc1e7e97ea3a82ae38d42497f719d4813bf87177f1c2fc5c1645bc4028"
    )
    totals = Counter()
    for row in json.loads(raw):
        if row["funds"] != 5400:
            continue
        w, doors, words, n, overlaps = E["R"]["replay"](row)
        assert not overlaps
        base = E["R"]["trips"](doors, words, n)[81:136]
        tab = {}
        for k, (a, c) in SETTINGS.items():
            data = base if k == "base" else CP["trial"](row, w, doors, base, k)[0]
            tab[k] = coefficients(data, w, doors, a, c)
            totals[w, k] += 1
        compare(tab)
    assert totals == Counter({p: 6 for p in product((0, 2), SETTINGS)})
    pure()
    print(
        "B at 12 openings. Three independent settings and a fourth test. Both entropies rise. Pure overlap bounded."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
