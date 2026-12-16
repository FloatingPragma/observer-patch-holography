"""Recover pair coherence from the five ordinary Q outcomes after four visits."""

import json
from fractions import Fraction
from math import cos, log, pi, sin
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import q_release as qr

OUT = Path(__file__).with_suffix(".json")
VALUES = (0, 2, -2, 4, -4)  # in ninths
X = (0, 1, -1, 0)
Y = (1, 0, 0, -1)
MARKS = {
    "none": (0,) * 4,
    "pair": tuple(map(abs, X)),
    "X": X,
    "Y": Y,
    "word": tuple(range(4)),
}


def detector(p, h, s):
    """First sharp field answer on all six words, including both BC hops."""
    q = tuple(p.reg["panels"]["Q"]["tap"])
    out = []
    for i in range(len(s.words)):
        e = qr.sharp(h, s, i, False)
        reply = qr.fb.step(p.chart, (e, [Fraction()] * len(p.chart.area)))[0][q]
        out.append(9 * reply)
    assert set(out) == set(VALUES)
    return np.equal.outer(VALUES, out).astype(float)


def code(labels):
    """One fixed vector per trit. Specify the coherent zero pair by its sign."""
    if labels not in (X, Y):
        raise ValueError("Expected an X or Y trit")
    vectors = np.equal.outer(labels, (-1, 0, 1)).astype(float)
    vectors[:, 1] /= np.sqrt(2)
    if labels == X:
        vectors[3, 1] *= -1
    return vectors


def sides(team):
    """A matrix of amplitudes for two disjoint teams of endpoint registers."""
    if team not in ("AC", "AD"):
        raise ValueError("Use AC or AD")

    def index(w, t):
        return sum(1 << i for i, x in enumerate(t) if x in w)

    complement = sorted(set("ABCD") - set(team))
    a = np.zeros((4, 4, 4))
    for j, w in enumerate(qr.NAMES):
        a[j, index(w, team), index(w, complement)] = 1
    return a


def controls(s, ids):
    step = np.column_stack([s.evolve(2, v) for v in np.eye(len(s.words))])
    outer = expm(-1j * s._generator((1, 2)))
    first = np.column_stack([s.evolve(1, v) for v in np.eye(len(s.words))])
    a, b, c, d = ids
    assert abs(first[a, a] - first[d, d]) < 1e-14
    u, v = first[b, b] / first[a, a], first[c, c] / first[a, a]
    return step[:, ids], outer[:, ids], u, v


def trial(x, mark):
    """Copy a specified label and ignore it. No selection of the copying result."""
    labels = MARKS[mark]
    return np.outer(x, x.conj()) * np.equal.outer(labels, labels)


def read(unitary, detector, rho):
    rates = detector @ np.diag(unitary @ rho @ unitary.conj().T).real
    if min(rates) < -1e-13 or abs(sum(rates) - 1) > 1e-13:
        raise ValueError("Unphysical terminal distribution")
    return np.maximum(rates, 0.0)


def witness(rates, u, v):
    """Infer both middle-pair defects from one terminal histogram, given support."""
    rates = np.asarray(rates, dtype=float)
    if rates.shape != (5,) or np.min(rates) < -1e-12 or abs(sum(rates) - 1) > 1e-12:
        raise ValueError("Need all five Q frequencies")
    r, t = abs(u), abs(v)
    if not (0 < r < 1 and 0 < t < 1):
        raise ValueError("Unresolved stay or hop")
    hops = np.array([1 - r * r, 1 - t * t])
    p = sum(rates[3:] / hops)
    z = r * t
    # Deficit vanishes exactly on two known superpositions (one phase rotated).
    weights = np.array([0.0, 1.0, 1.0, *(0.5 * (1 - (1 - z) / hops))])
    gap = rates @ weights
    angle = np.angle(u * v.conjugate())
    wrong = (
        np.sqrt(max(0.0, gap) / z) + np.sqrt(max(0.0, p)) * abs(sin(angle / 2))
    ) ** 2
    return {
        "active": p,
        "deficit": gap,
        "wrong_pair_upper": min(1.0, wrong),
        "tv_gain": float(np.ptp(weights)),
    }


def entropy(weights):
    return -sum(p * log(p) for p in weights if p > 1e-28)


def balance(x, team, labels):
    matrix = np.einsum("i,ijk->jk", x, sides(team))
    joint = np.linalg.eigvalsh(matrix @ matrix.conj().T)
    trit = np.equal.outer((-1, 0, 1), labels) @ (abs(x) ** 2)
    return {"side": entropy(joint), "trit": entropy(trit), "edge": trit[1] * log(2)}


def report():
    p, h, s, ids = qr.apparatus()
    detector_Q = detector(p, h, s)
    step, outer, u, v = controls(s, ids)
    records = {}
    for name, n, phase in [
        ("minus", -3, 1),
        ("quarter", -1, 1),
        ("AD", 0, 1),
        ("three_quarters", 1, 1),
        ("plus", 3, 1),
        ("complex", 1, 1j),
    ]:
        launch = cos(n * pi / 12) * s.launch()
        launch[ids[-1]] = phase * sin(n * pi / 12)
        x = s.evolve(2, launch)[ids]
        assert abs(np.vdot(x, x) - 1) < 1e-13
        row = {
            "theta_in_twelfths": n,
            "phase": "i" if phase == 1j else "1",
            "AC": balance(x, "AC", X),
            "AD": balance(x, "AD", Y),
        }
        for mark in MARKS:
            rho = trial(x, mark)
            rates = read(step, detector_Q, rho)
            outer_rates = read(outer, detector_Q, rho)
            row[mark] = dict(
                Q=rates.tolist(),
                extra_outer_error=sum(outer_rates[1:3]),
                **witness(rates, u, v),
            )
        records[name] = row
    return {
        "manifest": p.faces["runs"]["level202-r3000"],
        "Q": p.reg["panels"]["Q"]["tap"],
        "ninths": list(VALUES),
        "stay": [[z.real, z.imag] for z in (u, v)],
        "records": records,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
