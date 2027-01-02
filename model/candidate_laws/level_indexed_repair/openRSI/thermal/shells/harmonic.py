"""Compute the harmonic prediction from issued counts. See HARMONIC.md."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
from math import sqrt

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "radial.py"))
G = R["G"]
N = 560
F = 10**24
S = 3 * 10**15


def graph(links):
    loc = {u: i for i, u in enumerate(links)}
    triples = [tuple(loc.get(v, len(loc)) for v in links[u]) for u in links]
    assert len(loc) == 6426
    z = [10**10] * len(loc) + [0]
    for _ in range(800):
        z = [(z[i] + z[j] + z[k] + 2) // 3 for i, j, k in triples] + [0]
    assert Q(max(z), 10**10) < (1 - Q(49, 40000)) ** 800
    return triples


def coeff():
    f = [F]
    for k in range(1, N + 1):
        f.append(f[-1] * (2 * k - 3) * 138 // (2 * k * 145))
    result = [
        sum(a * b for a, b in zip(f, f[r:])) * (2 if r else 1) for r in range(N + 1)
    ]
    assert sum(map(abs, result)) <= 4 * F * F
    error = Q(138, 145) ** (N + 1) + Q(N * (N + 1), 2 * F)
    bound = Q(29, 5) * (120000 * error + Q(81 * N * (N + 1), 2 * S))
    assert bound < Q(1, 10**6)
    return result


def lift(links, triples, c, books):
    issued = [sum(books[u][:3]) for u in links]
    assert sum(x * x for x in issued) < (3 * 120000) ** 2
    p = [0] * (len(links) + 1)
    v = [x * (S // 3) for x in issued] + [0]
    out = [x * c[0] for x in v]
    for n in range(1, N + 1):
        denom = 120060 if n == 1 else 60030
        p, v = (
            v,
            [
                (207 * v[t] + 40000 * (v[i] + v[j] + v[k])) // denom - p[t]
                for t, (i, j, k) in enumerate(triples)
            ]
            + [0],
        )
        out = [x + c[n] * y for x, y in zip(out, v, strict=True)]
    return {u: 29 * x / (20 * F * F * S) for u, x in zip(links, out[:-1], strict=True)}


def check():
    sink, links, hand, blank, rows = R["read"]()
    X, d, donors, launch = G["disk"](links)
    inv = {x: u for u, x in X.items()}
    chart = R["complex_at"]
    coef = R["PRED"]
    q = 16384
    source = G["CENTER"]
    (row,) = [values for dose, s, values, _ in rows if dose == q and s == source]
    middle = dict(zip(links, row, strict=True))
    R["audit"](links, hand, sink, middle, {source: q})
    second, pair, _ = R["pair_data"]()
    assert links == second
    c = coeff()
    triples = graph(links)
    data = [middle, *pair]
    scalar = [lift(links, triples, c, b) for b in data]

    def slope(x, at):
        return sum(chart(X[v]) * at(inv[G["add"](x, X[v])]) for v in donors) / 9

    def angle(x, b):
        return slope(x, lambda u: sum(b[u][:3]) / 3)

    comparisons = []
    for x in X.values():
        k = G["norm"](x)
        if 16 <= k < 121:
            expected = -q * coef * chart(x) / k**1.5
            force = slope(x, scalar[0].__getitem__)
            ratio = force / expected
            assert ratio.real > 0.98 and abs(ratio - 1) < 0.103
            comparisons.append((k, ratio, abs(angle(x, middle) / force) / sqrt(k)))
    assert len(comparisons) == 255
    for lo, hi in R["BANDS"]:
        ratios = [z.real for k, z, _ in comparisons if lo * lo <= k < hi * hi]
        print(lo, hi, len(ratios), round(sum(ratios) / len(ratios), 5))
    print(
        "Central spread",
        min(w for _, _, w in comparisons),
        max(w for _, _, w in comparisons),
    )

    assert all(0.915 < w < 1.016 for _, _, w in comparisons)
    # Retrospective comparison on the two single admissions.
    ticks = [[sum(b[u][3:]) for b in pair[:2]] for u in (381, 2013)]
    assert ticks == [[10950, 4493], [4488, 10586]]
    assert Q(10950 * 10586, 4493 * 4488) > Q(57, 10)
    for u, first, second in ((381, 427.307, 95.059), (2013, 95.380, 421.533)):
        assert (
            abs(scalar[1][u] - first) < 0.0005 and abs(scalar[2][u] - second) < 0.0005
        )
    drop = scalar[3][1122] - scalar[3][1465]
    assert 347.76 < drop < 347.77
    for u in R["SITES"]:
        x = X[u]
        r = chart(x).real
        target = q * coef * r / (r * r + 27) ** 1.5
        a, b, both = [slope(x, k.__getitem__) for k in scalar[1:]]
        assert max(abs(both / target + 1), abs((a + b) / target + 1)) < 0.027
        assert abs((both - a - b) / target) < 0.016
        ray = angle(x, pair[2])
        for v in donors:
            item = pair[2][inv[G["add"](x, X[v])]]
            assert sum(item[:3]) == sum(item[3:])
        print(
            u,
            r,
            "projected",
            round(-both.real / target, 5),
            "bend/redshift",
            round(-2 * ray.real / drop, 5),
            "fall/redshift",
            round(-both.real / drop, 5),
            "half bend per twice the scale",
            round(ray.real, 4),
            "coupled",
            round(ray.real / both.real, 5),
            "clock",
            round(scalar[3][u], 5),
        )
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
