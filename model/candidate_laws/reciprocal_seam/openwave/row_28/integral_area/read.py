"""Bound the whole integer measure with short rounded returns from one circuit."""

from fractions import Fraction as Q
from hashlib import sha256
from math import ceil, floor, comb
import json
from pathlib import Path
from model.candidate_laws.reciprocal_seam.openwave.row_28.operational_endpoint import (
    read as loop,
)

HERE = Path(__file__).resolve().parent
DIGITS = 8
N = 65


def weights(n):
    """R=(1-T_n((101-50m)/99)/T_n(101/99))/m in the return basis."""
    # Integer-scaled monomial coefficients of 99^k T_k.
    prev, now = [1], [101, -50]
    for _ in range(1, n):
        nxt = [0] * (len(now) + 1)
        for i, c in enumerate(now):
            nxt[i] += 202 * c
            nxt[i + 1] -= 100 * c
        for i, c in enumerate(prev):
            nxt[i] -= 99**2 * c
        prev, now = now, nxt
    # m r_k = 2 r_k - r_{k+1} - r_{k-1}, r_{-1}=r_0.
    v = [0] * n
    for b in reversed(now[1:]):
        out = [0] * n
        assert v[-1] == 0
        for i, c in enumerate(v[:-1]):
            out[i] += 2 * c
            out[i + 1] -= c
            out[max(0, i - 1)] -= c
        out[0] -= b
        v = out
    assert now[0] > 99**n
    return [Q(a, now[0]) for a in v], Q(99**n, now[0])


def positive_gap(p):
    # All nonzero roots are real. p(1/25 - t) has no nonnegative root.
    return all(
        sum(p[i] * comb(i, j) * Q(1, 25) ** (i - j) for i in range(j, len(p)))
        * (-1) ** j
        * p[0]
        > 0
        for j in range(len(p))
    )


def interval(rounded, digits):
    w, delta = weights(len(rounded))
    value = sum(v * b for v, b in zip(w, rounded))
    err = sum(map(abs, w)) / 2
    factor = Q(2, 3 * 10**digits)
    return (value - err) * factor / (1 + delta), (value + err) * factor / (1 - delta)


def compatible(lo, hi):
    """All candidate (area, absolute sum) at this resolution."""
    if not 5 < lo <= hi < 6:
        raise ValueError("no separation from an integer")
    if any(ceil(h * lo) <= floor(h * hi) for h in range(1, 50)):
        raise ValueError("unresolved small surface")
    candidates = []
    for y in (2, 4, 6):
        a = ceil(y * y / (6 - lo))
        b = floor(y * y / (6 - hi))
        if b - a > 10000:
            raise ValueError("insufficient precision")
        candidates.extend([h, y] for h in range(max(50, a), b + 1))
    return candidates


def panel(changed):
    g, r, e = loop.charts.archive(2)
    c = loop.charts.sphere_chart("observer 0", "registered", g, r, e)
    areas = list(c.areas)
    i = 1
    assert areas[i] == 1 and any(0 in c.seams[t] for t in c.curl[i])
    if changed:
        k = max((j for j in range(len(areas)) if j != i), key=areas.__getitem__)
        areas[k] -= Q(3, 2)
    p = loop.polynomial(c.curl, areas, len(c.seams))
    assert positive_gap(p)
    x = [u[0] for u in loop.readbacks(c.curl, areas, {i: 1}, [i], N - 1)]
    readings = [round(t * 10**DIGITS) for t in x]
    lo, hi = interval(readings, DIGITS)
    pairs = compatible(lo, hi)
    assert pairs == [[int(6 * sum(areas)), 6]]
    return dict(
        control=changed,
        seams=[list(c.seams[t]) for t in c.curl[i]],
        gap_polynomial_sha256=sha256(str(list(map(str, p))).encode()).hexdigest(),
        readings=readings,
        interval=list(map(str, [lo, hi])),
        approx=[float(lo), float(hi)],
        area_and_height=pairs,
    )


def record():
    assert (
        sha256((loop.RUNS / "manifest.json").read_bytes()).hexdigest() == loop.MANIFEST
    )
    w, err = weights(N)
    # 202 is a prediction of the finite chart identity, not a measured inverse.
    total = 60 * 4**202
    response = 6 - Q(36, total)
    assert compatible(response, response) == [[total, 6]]
    return dict(
        release="20261203-electric-seams-v1",
        manifest_sha256=loop.MANIFEST,
        digits=DIGITS,
        length=N,
        relative_filter_bound=str(err),
        noise_gain=str(Q(2, 3) * sum(map(abs, w))),
        level2=[panel(c) for c in (False, True)],
        level202_prediction=dict(
            exact_corner_response=str(response),
            implied_corner_counts=compatible(response, response),
            gap_to_next_corner=str(Q(36, total * (total + 1))),
        ),
    )


if __name__ == "__main__":
    print(json.dumps(record(), indent=2))
