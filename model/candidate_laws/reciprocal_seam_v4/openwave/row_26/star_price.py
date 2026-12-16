"""Unbooked contact probes of a passive zero, using only P's second field bin."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import json
from math import asin, sqrt
from pathlib import Path

import numpy as np

from ...dynamics import CHARGE_THIRDS, Sector
from . import face_balance, rail_flux, rail_work

OUT = Path(__file__).with_suffix(".json")
WORDS = ("", "A", "B", "D", "E", "AD", "AE", "BE")
PAIRS = ("AB", "DE")
CODES = {"A": 156, "B": -156, "D": -4, "E": 4}


def chart():
    faces, reg = rail_work.survey()
    names = rail_work.rm.NAMES
    edges = [names[i] + names[j] for i, j, *_ in reg["edges"]]
    raw = json.loads(rail_flux.OUT.read_text())
    assert raw["chart_sha256"] == reg["chart_sha256"]
    g = rail_flux.Chart({a: b for a, *b in raw["adjacency"]})
    tap = tuple(reg["panels"]["P"]["tap"])
    list(g.series(tap, 1))
    return faces["homes"], edges, g, tap


def prepare(word, h, edges):
    """Each occupied centre has all three arms, outward value -1."""
    labels = dict.fromkeys(h.values(), 0)
    e = defaultdict(F)
    for centre in word:
        arms = [edge.replace(centre, "") for edge in edges if centre in edge]
        assert len(arms) == 3 and all(labels[h[k]] == 0 for k in [centre, *arms])
        labels[h[centre]] = 5
        for k in arms:
            labels[h[k]] = 1
            face_balance.add(e, (h[centre], h[k]), -1)
    for a, t in labels.items():
        assert sum(x for (u, _), x in e.items() if u == a) == CHARGE_THIRDS[t]
    return labels, e


def contact(labels, e, edge):
    s = Sector([edge], {k: labels[k] for k in edge}, [int(e[edge])])
    assert s.exterior == tuple(
        sum(v for (u, y), v in e.items() if u == x and y not in edge) for x in s.owners
    )
    i = int(s.swaps[0, 0])
    if i == 0:
        return {0: np.ones(4)}
    jump = s.fluxes[i][0] - s.fluxes[0][0]
    one = s.evolve(1)
    disturbed = sum(
        abs(a) ** 2 * abs(s.evolve(1, v)[i]) ** 2
        for a, v in zip(one, np.eye(2), strict=True)
    )
    rates = np.array(
        [
            abs(one[i]) ** 2,
            abs(s.evolve(2)[i]) ** 2,
            disturbed,
            abs(s.evolve(3)[i]) ** 2,
        ]
    )
    return {0: 1 - rates, jump: rates}


def table(word, setup):
    h, edges, g, tap = setup
    labels, e = prepare(word, h, edges)
    pairs = [tuple(h[a] for a in name) for name in PAIRS]
    laws = [contact(labels, e, t) for t in pairs]
    bins = {}
    for a, b in product(*laws):
        q = e.copy()
        for t, j in zip(pairs, (a, b), strict=True):
            face_balance.add(q, t, j)
        state = q, [F()] * len(g.area)
        for _ in range(2):
            state = face_balance.step(g, state)
        code = 162 * state[0][tap]
        assert code == 39 * a - b
        bins[int(code)] = laws[0][a] * laws[1][b]
    return bins


def count(code):
    """A signed integer bin gives the number of transferred contacts."""
    a = round(code / 156)
    b = 39 * a - code // 4
    assert 4 * (39 * a - b) == code and max(abs(a), abs(b)) <= 1
    return abs(a) + abs(b)


def infer(one, two, marked):
    """Mean counts only. Assume a resolved first branch and positive pricing."""
    if one == 0:
        assert two == marked == 0
        return {"stars": 0.0, "electric": 0.0}
    p = 1 - marked / (2 * one)
    m = one / p
    s = 1 - two / (4 * one)
    w = asin(sqrt(s))
    g = w * sqrt(p / s)
    d = w * sqrt(1 - p / s)
    return dict(
        stars=m,
        hop=p,
        electric=3 * m * d / 4,
        exchange=g,
        detuning=d,
        three=one * (3 - 4 * s) ** 2,
    )


def recover(histogram, p):
    """Decode nonempty hit subsets first, then infer the missing probability."""
    weights = {}
    for word in sorted(WORDS, key=len, reverse=True):
        detected = histogram.get(sum(CODES[c] for c in word), 0.0)
        weights[word] = detected / p ** len(word) - sum(
            rate * (1 - p) ** (len(other) - len(word))
            for other, rate in weights.items()
            if set(word) < set(other)
        )
    return weights


def report():
    setup = chart()
    tables = {w: table(w, setup) for w in WORDS}
    union = sorted(set().union(*tables.values()))
    assert len(union) == 8
    means = np.array(
        [sum(count(b) * q for b, q in dist.items()) for dist in tables.values()]
    )
    avg = means.mean(axis=0)
    hist = {
        k: float(sum(dist[k][0] for dist in tables.values() if k in dist) / len(tables))
        for k in union
    }
    decoded = infer(*avg[:3])
    return dict(
        chart=rail_work.rm.CHART,
        tap=setup[-1],
        codes=union,
        means_1_2_marked_3={
            w: row.tolist() for w, row in zip(WORDS, means, strict=True)
        },
        uniform=avg.tolist(),
        read=decoded,
        first_histogram=hist,
        recovered=recover(hist, decoded["hop"]),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
