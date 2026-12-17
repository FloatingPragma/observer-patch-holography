"""With a compensated code, does the held-pair price conceal a charge phase?"""

import json
from collections import defaultdict
from functools import cache
from itertools import combinations, pairwise
from math import cos, hypot, sin
from pathlib import Path

import numpy as np

from ....reciprocal_seam_v4 import cell, delivery
from ... import detector
from ... import dynamics as law
from ...research.holography.band.bridge.passage import paired_chart
from . import site_gate as base

OUT = Path(__file__).with_suffix(".json")
BIAS = (0, -1, -2)
MENU = [(0, 3), (76, 2), (112, 3), (22, 2), (76, 3), (153, 2)]
REF = (790, 796, 785, 787)


def register():
    record = base.line.registration()
    a, b, c, d = record["line_suffix"]
    stress = base.line.stress
    ports = np.zeros((2, 3), dtype=int)
    edges = set()
    for row in stress.panel()[2]:
        pair = [x - stress.BASE for x in row["owners"]]
        edges.add(frozenset(pair))
        if pair == [b, a]:
            slots = row["slots"]
        for i, j, k in zip(pair, row["slots"], row["ports"], strict=True):
            if i in (b, a):
                ports[(b, a).index(i), j] = k
    links = [*pairwise((b, *REF)), (b, c), (c, d), (d, 1107), (a, 1112), (a, 1114)]
    assert all(frozenset(link) in edges for link in links)
    chart = paired_chart(detector.table(), ports, [0, 1], slots)
    assert chart == 30
    return dict(record, ports=ports.tolist(), chart=chart, held=REF)


def columns(e, count):
    """Amplitude of being at A for each supplied label. Keep the two routes separate."""
    assert e in BIAS
    z = defaultdict(lambda: np.zeros(5, complex))
    for i in cell.LABELS:
        prim = law.primary([i, 0], [(0, 1)], [e])
        out = law.release(prim, [(0, 1)], count)
        for (word, field, tape), amp in out.items():
            if word == (0, i):
                assert field == (e - law.Q[i],)
                z[tape][i - 1] += amp
    assert len(z) == 2
    # Reference chain waits with its own diagonal, counted at every free visit.
    return np.array(list(z.values())) * np.exp(
        -1j * count * cell.reference_prices() / 108
    )


@cache
def optics():
    charts, turns = delivery.operator_state_tables()
    c = np.asarray(charts[30])
    corrected = c.conj().T @ (np.asarray(turns) @ c)
    blades = np.array([np.array(b, complex) for _, b in delivery.probe_blades()])
    return corrected, blades


def rates(z):
    turns, blades = optics()
    p = sum(delivery.detect(turns, v, blades) for v in z)
    return np.array([p[i, j] for i, j in MENU])


@cache
def calibration():
    """Calibrate six real coordinates of the three charge coherences."""
    vs = np.array([cell.Q == q for q in (1, 0, -3)], dtype=complex)
    d = [rates([v]) for v in vs]
    probes = [
        rates([vs[i] + s * vs[j]]) - d[i] - d[j]
        for i, j in combinations(range(3), 2)
        for s in (1, 1j)
    ]
    return np.sum(d, axis=0) / 2, np.column_stack(probes)


def extract(p):
    offset, matrix = calibration()
    coords = np.linalg.solve(matrix, np.array(p) - offset)
    return coords[::2] + 1j * coords[1::2]


def reference(e, g, chi):
    """One-turn row overlaps between charges. Omit parked phases."""
    arms = []
    for q in (1, 0, -3):
        d = ((e - q) ** 2 - e**2) * chi / 2
        w = hypot(g, d)
        t = sin(w) / w
        arms.append(np.exp(-1j * d) * np.array([1j * g * t, cos(w) - 1j * d * t]))
    return np.array([np.vdot(u, v) for u, v in combinations(arms, 2)])


def phase(rows, g, chi):
    coeff = []
    for e, bank in zip(BIAS, rows, strict=True):
        start, finish = map(extract, bank)
        coeff.append(finish / start / reference(e, g, chi))
    return np.angle(np.array(coeff[1:]) / coeff[0])


def sharp_calibration():
    # Same two holders as site_gate, in the earlier orientation A to B.
    p, s = (base.rate(1, 0, 2, strict) for strict in (False, True))
    t = (s - 0.5) / p
    g = np.arcsin(np.sqrt(p * (1 + t * t))) / hypot(1, t)
    return g, 2 * g * t / 3


def report():
    meta = register()
    g, chi = sharp_calibration()
    rows = np.array([[rates(columns(e, n)) for n in (0, 1)] for e in BIAS])
    r = [extract(y) / extract(x) for x, y in rows]
    return {
        **meta,
        "bias": BIAS,
        "menu": MENU,
        "rates": rows.tolist(),
        "visibility": np.abs(r).tolist(),
        "measured_angles": np.angle(r).tolist(),
        "angular_residuals": phase(rows, g, chi).tolist(),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
