"""Stationary payer mixtures sampled by an actual numbered outlet at observer 33."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce, lru_cache
from itertools import permutations
from math import isqrt, log, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
RAY = run_path(str(HERE.parent / "ray_map/read.py"))
SITES = (0, 7, 33, 65)
LAM = (F(1, 4),) * 4
BASIS = [tuple(F((j == i) - (j == 3)) for j in range(4)) for i in range(3)]


def counts(panel, book, cycles, mark):
    moves, paths = R["transitions"](panel, book)
    states, _ = R["partition"](panel, moves)
    paid = R["chronology"](panel, cycles, moves, paths, states)
    exits = {
        s: {
            u: RAY["outlet"](panel, shot)
            for u, shot in zip(
                SITES, cycles["".join(map(str, s))]["after"], strict=True
            )
        }
        for s in states
    }
    outlets = [
        (h, j)
        for h in SITES[1:]
        for j, v in enumerate(panel["doors"][str(h)])
        if v == panel["sink"]
    ]
    clocks = [Counter() for _ in SITES]
    optics = {}
    inside = {}
    for s in states:
        for j, step in enumerate(book["".join(map(str, s))]):
            h, d = paths[s, SITES[j]][0][-1]
            if (h, d) != mark:
                continue
            t = moves[s][SITES[j]]
            clocks[j][t] += 1
            # Each survey is a separate real second purchase after this very mark.
            after = []
            for u, shot, route in zip(
                SITES, step["after"], paths[s, SITES[j]][1], strict=True
            ):
                seen = RAY["outlet"](panel, shot)
                h, k = route[-1]
                assert (
                    seen
                    == exits[t][u]
                    == (h, (k - panel["doors"][str(h)].index(0)) % 3)
                )
                after.append(outlets.index((h, k)))
            assert t not in optics or optics[t] == after
            optics[t] = after
            inside[t] = tuple(paid[t][:2])
    assert all(set(row.values()) == {1} for row in clocks)
    return clocks, optics, inside


def law(rows, lam):
    keys = set.union(*(set(row) for row in rows))
    raw = {
        s: sum(weight * row[s] for weight, row in zip(lam, rows, strict=True))
        for s in keys
    }
    n = sum(raw.values())
    return n, {s: v / n for s, v in raw.items()}


def tangent(rows, prob, n, b):
    ds = {s: sum(w * r[s] for w, r in zip(b, rows, strict=True)) for s in prob}
    dz = sum(ds.values())
    return {s: (v - prob[s] * dz) / n for s, v in ds.items()}


def readouts(mu, optics, inside):
    sky = [[F(0)] * 6 for _ in SITES]
    marginal = Counter()
    for s, v in mu.items():
        marginal[inside[s]] += v
        for i, o in enumerate(optics[s]):
            sky[i][o] += v
    return sky, marginal


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def sub(a, b):
    return [x - y for x, y in zip(a, b, strict=True)]


def det(a):
    n = len(a)
    return sum(
        (-1) ** sum(j > k for i, j in enumerate(p) for k in p[i + 1 :])
        * reduce(lambda x, y: x * y, (a[i][j] for i, j in enumerate(p)), 1)
        for p in permutations(range(n))
    )


def squared(edges, change, divisor):
    g = [[dot(a, b) for b in edges] for a in edges]
    dg = [
        [dot(a, v) + dot(u, b) for b, v in zip(edges, change, strict=True)]
        for a, u in zip(edges, change, strict=True)
    ]
    return det(g) / divisor, sum(
        det([dg[i] if j == i else row for j, row in enumerate(g)])
        for i in range(len(g))
    ) / divisor


def geometry(x, dx):
    e = [sub(row, x[0]) for row in x[1:]]
    de = [sub(row, dx[0]) for row in dx[1:]]
    c = [sub(x[0], x[1]), sub(x[2], x[3])]
    dc = [sub(dx[0], dx[1]), sub(dx[2], dx[3])]
    return squared(e, de, 36), squared(c, dc, 16)


def per_mark(rows, optics, inside):
    n, mu = law(rows, LAM)
    x, p = readouts(mu, optics, inside)
    results = []
    for b in BASIS:
        dx, dp = readouts(tangent(rows, mu, n, b), optics, inside)
        (v, dv), (a, da) = geometry(x, dx)
        results.append((dv, da, -sum(dp[i] * log(p[i]) for i in p)))
    return n, mu, x, p, v, a, results


def cross(a, b):
    return [
        a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
        for i in range(3)
    ]


def donors(d):
    full = [*d, -sum(d)]
    pos = sum(max(0, v) for v in full)
    assert pos > 0
    return tuple(v / pos for v in full)


@lru_cache(maxsize=None)
def log_box(p):
    # Exact atanh series with a geometric remainder for positive rational p.
    f = (p - 1) / (p + 1)
    r = f
    total = F(0)
    for j in range(160):
        total += 2 * r / (2 * j + 1)
        r *= f * f
    err = 2 * abs(r) / ((2 * 160 + 1) * (1 - f * f))
    return total - err, total + err


def entropy_box(p, dp):
    lo = hi = F(0)
    assert sum(dp.values()) == 0
    for k, x in p.items():
        a, b = log_box(x)
        lo += min(-dp[k] * a, -dp[k] * b)
        hi += max(-dp[k] * a, -dp[k] * b)
    assert hi - lo < F(1, 10**10)
    return lo, hi


def primitives(rows, table, inside, lam):
    n, mu = law(rows, lam)
    sky, prob = readouts(mu, table, inside)
    (v, _), (a, _) = geometry(sky, [[F(0)] * 6 for _ in SITES])
    h = -sum(z * log(z) for z in prob.values())
    return n / 54, v, a, h, sky


def entropy_value_box(prob):
    pairs = [log_box(v) for v in prob.values()]
    low = -sum(v * b for v, (_, b) in zip(prob.values(), pairs, strict=True))
    high = -sum(v * a for v, (a, _) in zip(prob.values(), pairs, strict=True))
    return low, high


def sqrt_box(z):
    unit = 10**14
    n = isqrt(z.numerator * unit**2 // z.denominator)
    return F(n, unit), F(n + 1, unit)


def finite_cadence(rows, table, inside, v0, a0, p0):
    # Hold the mark rate exactly. Transfer 0.003 away from donor 0, increase
    # donor 33 by 0.001, then compensate with a transfer between 65 and 7.
    u = F(1, 1000)

    def at(w):
        lam = (F(1, 4) - 3 * u, F(1, 4) + w, F(1, 4) + u, F(1, 4) + 2 * u - w)
        n, mu = law(rows, lam)
        assert n == 9 and sum(lam) == 1 and min(lam) > 0
        x, p = readouts(mu, table, inside)
        (v, _), (a, _) = geometry(x, [[F(0)] * 6 for _ in SITES])
        return v, a, p

    low, high = F(-1, 100), F(1, 100)
    assert at(low)[0] > v0 > at(high)[0]
    for _ in range(38):
        middle = (low + high) / 2
        if at(middle)[0] >= v0:
            low = middle
        else:
            high = middle
    assert at(low)[0] >= v0 >= at(high)[0]
    assert min(min(at(w)[2].values()) for w in (low, high)) > F(1, 32)
    # Each donor supplies three marked shots in the two varied columns.
    # Every probability row and the regional marginal have L1 speed <= 6/9.
    # The cut's area has speed <=4/3, and the entropy speed is <3.
    width = high - low
    _, a, p = at(low)
    hlo, hhi = entropy_value_box(p)
    base_lo, base_hi = entropy_value_box(p0)
    dh = (hlo - base_hi - 3 * width, hhi - base_lo + 3 * width)
    alo, ahi = sqrt_box(a)
    base_lo, base_hi = sqrt_box(a0)
    da = (alo - base_hi - F(4, 3) * width, ahi - base_lo + F(4, 3) * width)
    assert dh[0] > 0 and da[0] > 0
    return (low, high), dh, da


def analyze(archives, report=False):
    results = {}
    for side, components in archives.items():
        rows, mapping, inner = components
        assert tuple(r.total() for r in rows) == (9, 3, 21, 3)
        n, mu, x, ip, v, a, grads = per_mark(rows, mapping, inner)
        assert n / 54 == F(1, 6) and len(mu) == 21 and len(ip) == 8
        assert all(sum(row) == 1 for row in x)
        assert (v, a) == (
            (F(155513, 39182082048), F(1121, 124416))
            if side == 0
            else (F(40217, 9795520512), F(571, 746496))
        )
        assert v > 0 and a > 0
        dv, da, dH = zip(*grads, strict=True)
        results[side] = (components, n, mu, ip, v, a, dv, da, dH)
    # Match the two local clock rates and entropy distributions for every donor
    # mixture, directly from counts for each donor and each regional reading.
    a0, a1 = results[0][0], results[1][0]
    for r, k in zip(a0[0], a1[0], strict=True):
        c0, c1 = Counter(), Counter()
        for state, z in r.items():
            c0[a0[2][state]] += z
        for state, z in k.items():
            c1[a1[2][state]] += z
        assert c0 == c1

    shared = donors(cross(results[0][6], results[1][6]))
    dr = (F(6, 54), F(0), F(18, 54))
    output = {}
    for side, (components, n, mu, ip, v, a, dv, da, dH) in results.items():
        rows, table, inner = components
        dirs = {
            "fixed V and A": donors(cross(dv, da)),
            "fixed V and cadence": donors(cross(dv, dr)),
            "two clocks fixed V": shared,
            "fixed V; donor 7 fixed": donors(cross(dv, (0, 1, 0))),
            "fixed V; donor 0 fixed": donors(cross(dv, (1, 0, 0))),
        }
        panel = {}
        for name, b in dirs.items():
            assert dot(dv, b[:3]) == 0 and sum(b) == 0
            dd = tangent(rows, mu, n, b)
            dx, dh = readouts(dd, table, inner)
            (volume, change), (area, area_change) = geometry(
                readouts(mu, table, inner)[0], dx
            )
            assert (
                (volume, area) == (v, a)
                and change == 0
                and area_change == dot(da, b[:3])
            )
            h0, h1 = entropy_box(ip, dh)
            assert not h0 <= 0 <= h1
            hh = float((h1 + h0) / 2)
            aa = float(area_change) / (2 * sqrt(a))
            if name == "fixed V and A":
                assert area_change == 0
            if name == "fixed V and cadence":
                assert dot(dr, b[:3]) == 0 and area_change > 0 and h0 > 0
            if name == "two clocks fixed V":
                assert area_change < 0 and h1 < 0
            if side == 0 and name == "fixed V; donor 7 fixed":
                assert area_change < 0 and h0 > 0
            if side == 0 and name == "fixed V; donor 0 fixed":
                assert area_change > 0 and h0 > 0
            step = F(1, 100000)
            minus, plus = [
                primitives(
                    rows,
                    table,
                    inner,
                    tuple(w + z * step * t for w, t in zip(LAM, b, strict=True)),
                )
                for z in (-1, 1)
            ]
            for i, observed in ((1, 0.0), (2, aa), (3, hh)):
                measure = (lambda q: q) if i == 3 else sqrt
                check = (measure(plus[i]) - measure(minus[i])) / float(2 * step)
                assert abs(check - observed) < 2e-7
            panel[name] = (b, hh, aa)
            if report:
                print(
                    "33 door",
                    side,
                    name,
                    tuple(map(str, b)),
                    f"dH={hh:+.8f}, dA={aa:+.8f}",
                )
        initial = primitives(rows, table, inner, LAM)
        held = primitives(rows, table, inner, tuple(F(i, 5) for i in (2, 1, 1, 1)))
        assert held[0] == initial[0] == F(1, 6)
        panel["held"] = (held[1], held[2], held[3], held[4])
        root, dh, da = finite_cadence(rows, table, inner, v, a, ip)
        panel["fixed finite"] = (root, dh, da)
        if report:
            print(
                "Finite, exact fixed cadence and V: 33 door",
                side,
                "donor-7 shift",
                tuple(map(float, root)),
                "ΔH",
                tuple(map(float, dh)),
                "ΔA",
                tuple(map(float, da)),
            )
        if report:
            print("33 door", side, "marked settings", len(mu), "reference V²,A²", v, a)
            for weights, res in (([1] * 4, initial), ([2, 1, 1, 1], held)):
                denom = sum(w * r.total() for w, r in zip(weights, rows, strict=True))
                print(
                    "   weights",
                    weights,
                    "tick rate",
                    res[0],
                    "row denominator",
                    denom,
                    "exit rows",
                    [[int(z * denom) for z in m] for m in res[4]],
                    "H,V,A",
                    res[3],
                    sqrt(res[1]),
                    sqrt(res[2]),
                )
        output[side] = panel
    return output


def run():
    base = R["HERE"]
    panels = R["load"](base.parents[2] / "books.json.gz")
    cases = R["load"](base / "books.json.gz")
    cycles = R["load"](base / "cycles.json.gz")
    reference = None
    for key in sorted(panels):
        folded = {
            side: counts(panels[key], cases[key], cycles[key], (33, side))
            for side in (0, 1)
        }
        result = analyze(folded, report=reference is None)
        if reference is not None:
            assert reference == result
        reference = result
    print(
        "Verified both numbered clocks and all paid survey outcomes on the four archive panels."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
