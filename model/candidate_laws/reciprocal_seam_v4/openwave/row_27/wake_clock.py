"""Separate the BK beat from the local exchange angle on the remote pulse."""

from fractions import Fraction
from itertools import permutations
import json
from math import asin, hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import passive_wake as wake
from ..row_26 import balanced_signal

OUT = Path(__file__).with_suffix(".json")
STOPS = (1, 129, 4097)
EPS = 0.0005


def read(p, labels, e, edge):
    assert e[edge].denominator == 1
    m = wake.fr.pw.Sector([edge], {x: labels[x] for x in edge}, [int(e[edge])])
    assert m.exterior == tuple(
        sum(e[x, y] for y in p.chart.rows[x] if y > 0 and y not in edge)
        for x in m.owners
    )
    hit = m.swaps[0, 0]
    rates = [float(abs(m.evolve(n)[hit]) ** 2) for n in STOPS]
    v = m.evolve(1)
    return rates, float((1 - np.vdot(v, v[m.swaps[0]]).real) / 2)


def bounds(hops, odd, eps=EPS):
    """Absolute interval on unknown clock angle from the branch 0 < w < pi/2."""
    a = abs(0.5 - odd)
    r = (max(a - eps, 0) / (hops[0] + eps), (a + eps) / (hops[0] - eps))
    u, v = (hypot(1, x) for x in r)
    lo, hi = 0.0, pi / 2
    for n, p in zip(STOPS, hops, strict=True):
        origin = (n // 4) * pi
        if not (origin <= n * lo < n * hi <= origin + pi / 2):
            raise ValueError("unresolved phase branch")
        lo = max(lo, (origin + asin(u * sqrt(p - eps))) / n)
        hi = min(hi, (origin + asin(v * sqrt(p + eps))) / n)
        assert lo < hi
    return dict(abs_r=r, beat=(lo, hi), exchange=(lo / v, hi / u))


def experiment(control, live):
    panel, labels, field, pairs, bk = wake.prepare(control)
    home = panel.faces["homes"]
    ab = (home["A"], home["B"])
    labels[bk[0]] = 2  # Same charge, distinguishable at the reference contact.
    start = labels.copy()
    before = read(panel, labels, field, ab)[0]
    if live:
        for edge in pairs:
            wake.fr.release(panel, edge, field, labels)
    flux = [Fraction()] * len(panel.chart.area)
    for _ in range(3):
        field, flux = wake.iw.wave.advance(panel.chart, field, flux)
    if live:
        for edge in pairs:
            wake.fr.release(panel, edge, field, labels)
    wake.fr.check_charges(field, labels)
    assert labels == start
    hops, odd = read(panel, labels, field, bk)
    return dict(
        AB_E=str(field[ab]),
        BK_E=str(field[bk]),
        before=before,
        reference=read(panel, labels, field, ab)[0] if live else None,
        hops=hops,
        odd=odd,
        **bounds(hops, odd),
    )


def reflected(field):
    """Same isolated BK endpoints, frozen exterior sums fixed by the new field."""
    _, labels, _, _, bk = wake.prepare(False)
    sector = wake.fr.pw.Sector([bk], {bk[0]: 2, bk[1]: labels[bk[1]]}, [field])
    assert sector.exterior == (1 - field, field)
    v = sector.evolve(1)
    hops = [float(abs(sector.evolve(n)[sector.swaps[0, 0]]) ** 2) for n in STOPS]
    return dict(
        BK_E=field, hops=hops, odd=float((1 - np.vdot(v, v[sector.swaps[0]]).real) / 2)
    )


def route(g, d):
    """Forecast A vacancies from two isolated meters, with both positive colours."""
    words = list(permutations((1, 2, 0)))  # A, B, K
    price = np.diag([2 * d * (1 - w.index(0)) for w in words])
    maps = []
    for j in (1, 0):
        swaps = []
        for word in words:
            turn = list(word)
            turn[j], turn[j + 1] = word[j + 1], word[j]
            swaps.append(words.index(tuple(turn)))
        maps.append(expm(-1j * (price - g * np.eye(6)[swaps])))
    v = m = np.eye(6)[0]
    for step in maps * 3:
        v = step @ v
        m = abs(step) ** 2 @ m
    vacancy = [w[0] == 0 for w in words]
    return float(sum(abs(v[vacancy]) ** 2)), float(sum(m[vacancy]))


def travel(panel, labels, field, ab, bk, record):
    """Predict first, then check the connected path using its true frozen exterior."""
    low, high = record["AB"]["exchange"]
    wmin, wmax = record["BK"]["beat"]
    small, large = sqrt(wmin**2 - high**2), sqrt(wmax**2 - low**2)
    assert abs(record["BK"]["odd"] - 0.5) > EPS
    sign = 1 if record["BK"]["odd"] < 0.5 else -1
    mean, marked = route((low + high) / 2, sign * (small + large) / 2)
    error = 6 * ((high - low) / 2 + large - small)
    names = wake.fr.pw.ORDER
    priority = {names[i] + names[j]: ticket for i, j, *_, ticket in panel.reg["edges"]}
    assert (priority["BK"], priority["AB"]) == (41, 42)
    m = wake.fr.pw.Sector(
        [bk, ab], {x: labels[x] for x in ab + bk}, [int(field[bk]), int(field[ab])]
    )
    assert m.layers == ((0,), (1,))
    assert m.exterior == tuple(
        sum(field[x, y] for y in panel.chart.rows[x] if y > 0 and y not in m.owners)
        for x in m.owners
    )
    vacancy = [w[m.owners.index(ab[0])] == 0 for w in m.words]
    rates = [float(sum(abs(m.evolve(n)[vacancy]) ** 2)) for n in range(1, 7)]
    return dict(
        A=rates, A6_prediction=[mean - error, mean + error], A6_marked_prediction=marked
    )


def returned(t):
    """Both meters start *after* the same six sharp transfers on fresh copies."""
    panel, labels, field, pairs, bk = balanced_signal.prepare(t, 0)
    ab = panel.faces["homes"]["A"], bk[0]
    labels[bk[0]] = 2
    start = labels.copy()
    initial = [str(field[ab]), str(field[bk])]
    z = [Fraction()] * len(panel.chart.area)
    paid, jumps = balanced_signal.launch(panel, labels, field, z, pairs)
    assert list(jumps.values()) == [4, -4, 4]
    for _ in range(3):
        field, z = wake.fr.balance.step(panel.chart, (field, z))
    back, reverse = balanced_signal.launch(panel, labels, field, z, pairs)
    assert all(reverse[d] == -j for d, j in jumps.items())
    assert labels == start and paid + back == ["0"] * 6
    assert field[ab] == field[bk] == t
    hops, odd = read(panel, labels, field, bk)
    reference, ref_odd = read(panel, labels, field, ab)
    record = dict(
        t=t,
        u=0,
        initial_AB_BK=initial,
        source_cost=paid + back,
        AB_E=str(field[ab]),
        BK_E=str(field[bk]),
        BK=dict(hops=hops, odd=odd, **bounds(hops, odd)),
        AB=dict(hops=reference, odd=ref_odd, **bounds(reference, ref_odd)),
    )
    record["travel"] = travel(panel, labels, field, ab, bk, record)
    return record


def ratio(first, second):
    return [first[0] / second[1], first[1] / second[0]]


def predict(angle, scale=(1, 1)):
    lo, hi = [a * b for a, b in zip(angle, scale, strict=True)]
    n = STOPS[-1]
    assert (n // 4) * pi < n * lo < n * hi < (n // 4 + 0.5) * pi
    return [sin(n * x) ** 2 for x in (lo, hi)]


def matched():
    zero, two = [returned(t) for t in (0, 2)]
    beat = ratio(zero["BK"]["beat"], two["BK"]["beat"])
    exchange = ratio(zero["BK"]["exchange"], two["BK"]["exchange"])
    base = two["AB"]["exchange"]
    ab = ratio(zero["AB"]["exchange"], base)
    width = pi / 4 + 3 / 108
    return dict(
        after=[zero, two],
        beat_ratio=beat,
        exchange_ratio=exchange,
        AB_from_raw_ratio=predict(base, beat),
        AB_from_exchange_ratio=predict(base, exchange),
        AB_ratio=ab,
        A6_clock_only_bound=6 * width * max(abs(value - 1) for value in ab),
        A6_contrast=zero["travel"]["A"][-1] - two["travel"]["A"][-1],
    )


def report():
    rows = [experiment(False, live) for live in (True, False)]
    for live, row in zip((True, False), rows, strict=True):
        assert row == experiment(True, live)

    # AB on active copies holds out a colour transfer against the BK decoder.
    blank = bounds(rows[0]["before"], 0.5)["exchange"]
    beat = ratio(rows[0]["beat"], rows[1]["beat"])
    return dict(
        stops=STOPS,
        eps=EPS,
        active=rows[0],
        parked=rows[1],
        beat_ratio=beat,
        exchange_ratio=ratio(rows[0]["exchange"], rows[1]["exchange"]),
        AB_from_exchange=predict(rows[0]["exchange"]),
        AB_from_raw_ratio=predict(blank, beat),
        reflected=[reflected(t) for t in (1, -1)],
        matched=matched(),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
