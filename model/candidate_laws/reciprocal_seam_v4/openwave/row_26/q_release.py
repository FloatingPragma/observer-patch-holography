"""Entropy and incoming field energy at Q from an unselected two-contact release."""

import json
from collections import defaultdict
from fractions import Fraction as F
from math import asin, cos, pi, sin
from pathlib import Path

import numpy as np

from ...dynamics import Sector
from . import face_balance as fb
from . import surface_metric as sm

OUT = Path(__file__).with_suffix(".json")
CLOCK = (1597177413, 1597177458)
NAMES = ("AD", "AC", "BD", "BC")


def apparatus():
    p = sm.setup(0)[0]
    h = {**p.faces["homes"], "Y": 1597177786}
    names = "GABCDEHJKLF"
    tickets = {names[i] + names[j]: a[-1] for i, j, *a in p.reg["edges"]}
    order = sorted(("AB", "BC", "CD"), key=tickets.get)
    assert order == ["BC", "AB", "CD"]
    edges = [(h[x], h[y]) for x, y in order]
    panel = Sector(edges, {h[x]: 5 if x in "AD" else 1 for x in "ABCD"}, [1, -2, 2])
    assert panel.layers == ((0,), (1, 2))
    addresses = [
        "".join(x for x in "ABCD" if w[panel.owners.index(h[x])] == 5)
        for w in panel.words
    ]
    return p, h, panel, [addresses.index(w) for w in NAMES]


def rates(panel, indices, angle, phase=1):
    v = cos(angle) * panel.launch()
    v[indices[-1]] = phase * sin(angle)
    out = abs(panel.evolve(2, v)) ** 2
    assert np.isclose(out[indices].sum(), 1, atol=1e-14, rtol=0)
    return out[indices].tolist()


def sharp(h, panel, i, shift):
    e = defaultdict(F)
    labels = dict(zip(panel.owners, panel.words[i], strict=True))
    for edge, j in zip(panel.edges, panel.fluxes[i], strict=True):
        fb.add(e, edge, F(j))
    for branch, j in zip(
        ("AG", "BK", "KY", "DL" if shift else "DE"), (-1, -2, -1, -1), strict=True
    ):
        a, b = branch
        fb.add(e, (h[a], h[b]), F(j))
        labels[h[b]] = 1
    labels[CLOCK[0]] = 4
    labels[CLOCK[1]] = 0
    sm.fd.bs.fr.check_charges(e, labels)
    return e


def perimeter(g, f):
    return [(d, g.index[d[::-1]]) for d in g.boundary[f]]


def probes(g, f, state):
    # One unit turn on each distinct neighbour. Read an edge towards
    # a different neighbour outside the pilot's first update.
    rim = perimeter(g, f)
    sides = sorted({j for _, j in rim})
    empty = fb.step(g, state)[0]
    e, z = state
    result = []
    for j in sides:
        d = next(
            d
            for d, k in rim
            if k != j and all(g.index[s[::-1]] != k for s in g.boundary[j])
        )
        probe = e.copy()
        for edge in g.boundary[j]:
            fb.add(probe, edge, 1)
        seen = fb.step(g, (probe, z))[0]
        result.append(
            {"send": g.boundary[j][0], "read": d, "transfer": seen[d] - empty[d]}
        )
    return result


def handoff(p, initial):
    g = p.chart
    q = tuple(p.reg["panels"]["Q"]["tap"])
    f = g.index[q[::-1]]
    start = (initial, [F()] * len(g.area))
    first = fb.step(g, start)
    second = fb.step(g, first)
    assert fb.density(g, f, start) == 0
    energy = fb.density(g, f, first)
    inward = [-fb.outward(d, f, j, start, first) for d, j in perimeter(g, f)]
    assert sum(inward) == energy
    # Other copies with a neutral upper held fixed until the receiving clock starts.
    assert CLOCK in g.boundary[f] and all(
        first[0][a, b] == 0 for a in CLOCK for b in g.rows[a] if b > 0
    )
    clock = Sector([CLOCK], {CLOCK[0]: 4, CLOCK[1]: 0}, [int(first[0][CLOCK])])
    return {
        "Q": [first[0][q], second[0][q]],
        "rim": [first[0][d] for d in g.boundary[f]],
        "incoming": inward,
        "stored": energy,
        "probes": probes(g, f, first),
        "clock": [float(abs(clock.evolve(n)[1]) ** 2) for n in (1, 2, 3, 4)],
    }


def report():
    p, h, panel, indices = apparatus()
    q = tuple(p.reg["panels"]["Q"]["tap"])
    g = p.chart
    f = g.index[q[::-1]]
    signals = {}
    for k, i in zip(NAMES, indices, strict=True):
        e = sharp(h, panel, i, False)
        control = handoff(p, sharp(h, panel, i, True))
        signals[k] = {
            "flux": panel.fluxes[i],
            "initial_square": sum(x * x for x in e.values()) / 2,
            **handoff(p, e),
            "shifted_Q": control["Q"],
            "shifted_energy": control["stored"],
        }
    return {
        "manifest": p.faces["runs"]["level202-r3000"],
        "Q": q,
        "outer_rim": g.boundary[f],
        "words": signals,
        "probabilities_AD_AC_BD_BC": {
            str(t): rates(panel, indices, t * pi / 12) for t in [-1, 0, 1]
        },
        "uniform_first": rates(panel, indices, asin(1 / 3) / 2),
        "phase_i": rates(panel, indices, pi / 12, 1j),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
