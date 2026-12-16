"""Compare the BC price with a calibrated electric phase control on Q copies."""

import json
from fractions import Fraction as F
from math import acos, asin, sqrt
from pathlib import Path

import numpy as np

from . import q_release as qr

OUT = Path(__file__).with_suffix(".json")
PHASE = F(1, 6)


def material(panel, ids):
    # A sharp closure at the second visit precedes a fresh BC visit.
    prob = qr.rates(panel, ids, 0)
    rows = {"AB": prob[2] + prob[3]}
    for name, idx in zip(qr.NAMES, ids, strict=True):
        if name in ("AC", "BD"):
            before = panel.launch() * 0
            before[idx] = 1
            after = panel.evolve(1, before)
            hop = float(abs(after[panel.swaps[0, idx]]) ** 2)
            odd = float(1 - np.vdot(after, after[panel.swaps[0]]).real) / 2
            rows[name] = [hop, odd]
    return rows


def phase_reference(panel, ids, s):
    """Use the AB electric reading before the two material visits."""
    electric = np.array([fields[1] for fields in panel.fluxes])
    hits = []
    for alpha in (1, -1, 1j):
        v = panel.launch()
        v[ids[-1]] = alpha
        v *= np.exp(-1j * float(s) * electric) / sqrt(2)
        hits.append(float(sum(abs(panel.evolve(2, v)[ids[1:3]]) ** 2)))
    return hits


def same_link(hits, w, plus, minus):
    a, b, _ = hits
    s = acos((a - b) / (a + b)) / 4
    return s, w * s / (minus - plus)


def phase_probe(graph, e, u, q, kappa, phase):
    """With c4 and exp(-i phase E_u), propagate the displaced first moments."""
    z = [F()] * len(graph.area)
    for edge, sign in ((u, -1), (u[::-1], 1)):
        f = graph.index[edge]
        z[f] += sign * kappa * phase / (3 * graph.area[f])
    return qr.fb.step(graph, (e, z))[0][q]


def infer(rates, v, plus, minus):
    """Inputs are frequencies and signed responses, no area or action constants."""
    g = asin(sqrt(rates["AB"]))
    hop, odd = rates["AC"]
    price = g * (0.5 - odd) / (4 * hop)
    slope = (plus - minus) / (2 * PHASE)
    field = v / (2 * slope)
    return {
        "exchange": g,
        "material": price,
        "field": field,
        "Z": float(field) / price,
        "BD_odd": 0.5 - 12 * price * rates["BD"][0] / g,
    }


def report(kappa=18):
    p, h, panel, ids = qr.apparatus()
    graph = p.chart
    q = tuple(p.reg["panels"]["Q"]["tap"])
    rim = graph.index[q[::-1]]
    assert graph.index[qr.CLOCK] == rim
    rates = material(panel, ids)
    refs = phase_reference(panel, ids, PHASE)
    rows = {}
    for name, idx in zip(qr.NAMES, ids, strict=True):
        e = qr.sharp(h, panel, idx, False)

        def signed(d, e=e):
            return [phase_probe(graph, e, d, q, kappa, t) for t in (-PHASE, F(), PHASE)]

        rows[name] = {
            "AB": signed(panel.edges[1]),
            "remote": signed(qr.CLOCK),
            "self": signed(q),
        }
    # An ordinary unit turn on the neighbour across the clock seam.
    launch = qr.sharp(h, panel, ids[0], False)
    turn = launch.copy()
    for d in graph.boundary[graph.index[qr.CLOCK[::-1]]]:
        qr.fb.add(turn, d, 1)
    v = rows["AD"]["remote"][1] - phase_probe(graph, turn, qr.CLOCK, q, kappa, F())
    minus, _, plus = rows["AD"]["remote"]
    result = infer(rates, v, plus, minus)
    # The sending face has electrical curl -4 on AC, +4 on BD.
    w = (rows["AC"]["remote"][1] - rows["BD"]["remote"][1]) / 8
    minus, _, plus = rows["AD"]["AB"]
    s, price = same_link(refs, w, plus, minus)
    result.update(
        phase_from_AB=s, field_from_AB=price, Z_from_AB=price / result["material"]
    )
    return {
        "AB_hits": refs,
        "manifest": p.faces["runs"]["level202-r3000"],
        "phase": PHASE,
        "Q": q,
        "control": qr.CLOCK,
        "BC_rates": rates,
        "Q_means": rows,
        "turn": v,
        "incoming": w,
        "decoded": result,
        "held_self_slope": -(v + w) / (2 * result["field"]),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
