"""Read signed moments on the D path alone, at a single fixed appointment."""

import json
from functools import cache
from math import pi, sqrt
from pathlib import Path

import numpy as np

from . import moment as m

d = m.d
OUT = Path(__file__).with_suffix(".json")


def virtual(size):
    """Bulk kernels on a compact packet after undoing the D tap difference."""
    _, F, _, L = d.forms(size)
    T, _, C = m.matrices(size)
    R, S = d.hermitian(F), d.hermitian(-1j * F)
    eye = np.eye(size)
    j = np.arange(size // 2)
    r = abs(np.subtract.outer(j, j))
    twice = np.kron((r**3 - r) / 12, np.eye(2))
    K = 2 * (eye - R) - 4 * (S @ S)
    W = -2 * (eye + 4 * C) - 4 * S
    fixed = K + R + 8 * (R - eye) @ twice
    return K, (L @ W + W @ L) / 4, (T @ W + W @ T) / 2 - fixed


def forms(size, anchor=0):
    """Pull back through prefix sums. Anchor choice changes scores outside the code."""
    cells = size // 2
    j = np.arange(cells)
    L = np.tri(cells) - (j >= (size - 4) // 4 + anchor)[:, None]
    prefix = np.kron(L, np.eye(2))
    return [2 * prefix.T @ form[8:-8, 8:-8] @ prefix for form in virtual(size + 16)]


@cache
def scores():
    return [tuple(m.split(x)) for x in forms(d.SIZE)]


def observed(packet):
    """Compute means of D records, including all blanks."""
    rho = packet.T @ packet.conj()
    p = float(1 / (1 + np.trace(rho).real))
    readings = [
        [float(p * np.vdot(piece, rho).real) for piece in score] for score in scores()
    ]
    return dict(blank=p, weighted=readings)


def recover(data, stop):
    k, h, t = [sum(line) / data["blank"] for line in data["weighted"]]
    label = d.marks.ORIGIN + stop / d.N
    M = -d.N * k
    return dict(
        M=M, E=label * M + h, P=(label**2 + d.N**-2) * M + 2 * label * h - t / d.N
    )


def row(name, pieces):
    idx, g = d.source(1 / 80, pieces)
    outputs = []
    for stop in d.STOPS:
        terms = np.stack([d.evolution(stop)[j] for j in idx], axis=1)
        packet = sqrt(pi) * (terms[:, :, 0] * g) @ terms[:, :, 1].T
        data = observed(packet)
        outputs.append(dict(stop=stop, data=data, reading=recover(data, stop)))
    return dict(name=name, appointments=outputs)


def report():
    return dict(
        scope="Single D-path terminal scores in simulation. Supplied tap, phase, matched source and sweep clock.",
        N=d.N,
        rows=[row(*a) for a in m.ARMS],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
