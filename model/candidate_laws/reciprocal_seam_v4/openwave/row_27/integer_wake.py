"""Integer handoff on the released-wave chart after sharp exchange pairs."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
import json
from math import acos, sqrt
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from ..row_26 import free_return as fr
from ..row_29 import released_wave as wave

OUT = Path(__file__).with_suffix(".json")
# One dart per oriented face. Signs give the number of turns.
LOOPS = [
    (7736, 7784, 1),
    (7781, 7783, 3),
    (7408, 7411, -3),
    (7412, 7415, -1),
    (7761, 7763, -1),
]


def setup():
    faces, reg = fr.pw.rail_work.survey()
    g, dist = wave.region()
    panel = SimpleNamespace(faces=faces, reg=reg, chart=g)
    ids = faces["homes"]
    labels = {ids[k]: t for k, t in zip(fr.pw.ORDER, fr.TYPES, strict=True)}
    return panel, dist, labels


def links(panel, labels):
    ids = [panel.faces["homes"][k] for k in fr.pw.ORDER]
    charge = fr.pw.CHARGE_THIRDS
    for i, j, *_ in panel.reg["edges"]:
        pair = ids[i], ids[j]
        jump = charge[labels[pair[1]]] - charge[labels[pair[0]]]
        if jump and jump % 2 == 0:
            yield fr.pw.ORDER[i] + fr.pw.ORDER[j], (pair, jump)


def wake(g, jumps, span, later):
    """Identical prior fields. Apply the jumps, free writes, then the inverse."""
    e, b = defaultdict(F), [F()] * len(g.area)
    for edge, j in jumps:
        fr.outside.add(e, edge, j)
    for _ in range(span):
        e, b = wave.advance(g, e, b)
    for edge, j in jumps:
        fr.outside.add(e, edge, -j)
    yield e
    for _ in range(later):
        e, b = wave.advance(g, e, b)
        yield e


def survey(panel, distance, options):
    g = panel.chart
    minima = {}
    for n in range(1, len(options) + 1):
        for names in combinations(options, n):
            if len(set("".join(names))) != 2 * n:
                continue
            edges = [options[name] for name in names]
            start = max(
                distance[g.index[d]] for edge, _ in edges for d in (edge, edge[::-1])
            )
            assert start <= 1
            lim = 3 - start
            denominators = []
            for e in wake(g, edges, 1, lim):
                denominators.append(min(x.denominator for x in e.values() if x))
            minima["+".join(names)] = denominators
    return minima


def meter(panel, edge, labels, e):
    assert e[edge].denominator == 1
    s = fr.pw.Sector([edge], {x: labels[x] for x in edge}, [int(e[edge])])
    assert s.exterior == tuple(
        sum(e[x, y] for y in panel.chart.rows[x] if y > 0 and y not in edge)
        for x in s.owners
    )
    v = s.evolve(1)
    k = s.swaps[0, 0]
    return [
        float(abs(v[k]) ** 2),
        float((1 - np.vdot(v, v[s.swaps[0]]).real) / 2),
        float(abs(s.evolve(2)[k]) ** 2),
    ]


# Add these turns times an integer t, without detuning either sharp release.
EXTRA = [(7432, 7435, 1), (7768, 7780, -2), (7748, 7751, -1)]


def half_gap(p1, p2):
    """On the first branch, no supplied exchange rate."""
    return acos(sqrt(p2 / (4 * p1)))


def inferred_k(rates, err=0.0):
    # Positive err gives the upper endpoint, negative the lower.
    (p, _, q), (u, _, v) = rates
    return sqrt(half_gap(u + err, v - err) ** 2 - half_gap(p - err, q + err) ** 2) / 2


def changed(panel, distance, labels, options, t=0):
    """Two free writes in the gap. The parked copy skips both disjoint rounds."""
    g = panel.chart
    edges = [options[name][0] for name in ("AB", "DL")]
    for edge in edges:
        for x in edge:
            assert all(distance[g.index[x, y]] <= 1 for y in g.rows[x] if y > 0)
    turns = [(*wave.link(a, b), v) for a, b, v in LOOPS]
    turns.extend((*wave.link(a, b), t * v) for a, b, v in EXTRA if t)
    assert all((a, b) in g.index for a, b, _ in turns)
    e = fr.outside.launch(panel, fr.TYPES, turns)
    fr.check_charges(e, labels)
    off = e.copy()
    active = labels.copy()

    def read(field):
        return [str(field[ij]) for ij in edges]

    def fire(sign):
        for edge in edges:
            jump = fr.release(panel, edge, e, active)
            assert jump == sign * 4
            fr.check_charges(e, active)

    before = read(e)
    fire(-1)
    for field in (e, off):
        first, b = wave.advance(g, field, [F()] * len(g.area))
        second, _ = wave.advance(g, first, b)
        if field is e:
            middle = read(first)
            delta = sum(second[ij] - first[ij] for ij in edges)
        field.update(second)
    fr.check_charges(off, labels)
    incoming = read(e)
    fire(1)
    assert labels == active
    rates = [meter(panel, edges[1], labels, f) for f in (e, off)]
    k = inferred_k(rates)
    return dict(
        loops=LOOPS,
        extra_multiplier=t,
        first_free=middle,
        work=str(-4 * delta / 108),
        inferred_work=-k * float(delta),
        spectral_k=k,
        interval_k=[inferred_k(rates, err) for err in (-1e-5, 1e-5)],
        AB_DL=[before, incoming, read(e), read(off)],
        active_parked_DL=rates,
    )


def report():
    panel, dist, labels = setup()
    options = dict(links(panel, labels))
    return dict(
        chart=panel.reg["chart_sha256"],
        min_denominator=survey(panel, dist, options),
        two_writes=changed(panel, dist, labels, options),
        extra_turns=EXTRA,
        controls=[changed(panel, dist, labels, options, t) for t in (-3, -6)],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
