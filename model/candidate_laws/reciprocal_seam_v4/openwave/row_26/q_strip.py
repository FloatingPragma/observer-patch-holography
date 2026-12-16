"""Calibrate kinetic coefficients and test one common pulse at Q, M and BK."""

import json
from cmath import exp, phase
from fractions import Fraction as F
from math import asin, sqrt
from pathlib import Path

from . import q_release as q

OUT = Path(__file__).with_suffix(".json")
UNIT = F(1, 6)
MANIFEST = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"


def link(a, b):
    return 1597170000 + a, 1597170000 + b


# Pulses exp(-isE) directed out of M.
PULSES = (link(7412, 7456), link(7764, 7784), link(7737, 7414))
READS = (
    link(7413, 7458),
    link(7414, 7415),
    link(7765, 7786),
    link(7409, 7420),
    *PULSES,
)


def order_signs(s, gain=1):
    """Fringe probabilities for controlled order with the two signed turns."""
    return [
        [(1 + z.real) / 2, (1 + z.imag) / 2]
        for z in (gain * exp(-1j * sign * float(s)) for sign in (1, -1))
    ]


def infer_angle(answers):
    a, b = (complex(2 * x - 1, 2 * y - 1) for x, y in answers)
    if a == 0 or b == 0:
        raise ValueError("The order fringe is unresolved")
    return phase(a.conjugate() * b) / 2


def next_record(g, first, strengths, kappa=18):
    e, magnetic = first
    shifted = magnetic.copy()
    for dart, s in zip(PULSES, strengths, strict=True):
        for d, sign in ((dart, -1), (dart[::-1], 1)):
            i = g.index[d]
            shifted[i] += sign * kappa * s / (3 * g.area[i])
    return q.fb.step(g, (e, shifted))[0]


def response(g, first, strengths, kappa=18):
    pos = next_record(g, first, strengths, kappa)
    neg = next_record(g, first, [-s for s in strengths], kappa)
    return [(pos[d] - neg[d]) / 2 for d in READS]


def coefficient(phase_pairs, shots):
    """Use the two isolated kicks. Reserve the third pulse and outer link."""
    a, b = map(infer_angle, phase_pairs)
    qhit, mhit, _ = shots[0][:3]
    khit = shots[1][2]
    return [a / float(qhit), -a / float(mhit), b / float(khit)]


def tolerances(eps, visibility):
    """Envelope about the nominal phase and electric readings, exact unit turn."""
    d = asin(2 * sqrt(2) * eps / visibility)
    s = float(UNIT)
    k = [(s - d) / (1 + eps), (s + d) / (1 - eps)]
    m = [(s - d) / (0.5 + eps), (s + d) / (0.5 - eps)]
    return {"phase_radius": d, "end": k, "middle": m}


def report():
    p, h, panel, ids = q.apparatus()
    assert p.faces["runs"]["level202-r3000"] == MANIFEST
    g = p.chart
    assert PULSES[:2] == (tuple(p.reg["panels"]["Q"]["tap"]), panel.edges[1])
    assert [g.index[d] for d in PULSES] == [3, 3, 3]
    assert [g.index[d] for d in READS[:4]] == [12, 3, 1, 10]
    assert not {g.index[d[::-1]] for d in READS[:4]} & {12, 3, 1, 10}
    settings = {
        "Q": (1, 0, 0),
        "AB": (0, 1, 0),
        "opposed": (1, -1, 0),
        "paired": (1, 1, 0),
        "uniform": (1, 1, -4),
        "equal_flux": (1, 1, -3),
    }
    phases = [order_signs(UNIT), order_signs(UNIT)]
    trials = {}
    for word, i in zip(q.NAMES, ids, strict=True):
        e = q.sharp(h, panel, i, False)
        first = q.fb.step(g, (e, [F()] * len(g.area)))
        assert all(d in g.index for d, val in first[0].items() if val)
        baseline = q.fb.step(g, first)[0]
        shots = {
            key: response(g, first, [UNIT * n for n in row])
            for key, row in settings.items()
        }
        trials[word] = {
            "blank": [str(baseline[d]) for d in READS],
            "response": {k: list(map(str, v)) for k, v in shots.items()},
            "kinetic": coefficient(phases, [shots["Q"], shots["AB"]]),
        }
    return {
        "manifest": MANIFEST,
        "source_darts": PULSES,
        "read_darts": READS,
        "order_controls": phases,
        "return_order_controls": {str(k): order_signs(k * UNIT) for k in (-3, -4)},
        "pulse_multiples": settings,
        "trials": trials,
        "design_at_1e-6": tolerances(1e-6, 0.9),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
