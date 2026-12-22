"""Evaluate a second analytic test on a commuting set of first pulses."""

import numpy as np
from flint import arb
from scipy.sparse import csr_matrix
from . import packet

# Eigenvalues of the same port on the two blocks, grouped by multiplicity.
COUNT = (1, 2, 1, 1)
RAY = (1, 0, -1, 0)


def incident(cycles):
    v, e, b = zip(
        *[(v, e, s) for v, row in enumerate(cycles) for e, s in row], strict=True
    )
    return csr_matrix((b, (v, e)), shape=(642, 1920), dtype=float)


def approx(cycles, gains, phase):
    # Fast search only, with a separate rigorous evaluation below.
    C = incident(cycles)
    beta = 2 / np.array(list(map(len, cycles)), float)[:, None]
    y = np.array([1 / 3, 1 / 3, -0.5, -0.5])
    angle = phase[:, None].astype(float) * RAY
    e = np.zeros_like(angle)
    for row in gains:
        s = np.sin(C @ angle)
        e += row[:, None] * y - C.T @ (beta * (s - (s @ COUNT)[:, None] / 5))
        angle += e / 3
        yield e[:, 0] + 2 * e[:, 1]


def phase(z):
    info, _ = packet.baseline.load()
    mesh = packet.response.reader.layout(info)
    pulses = np.zeros(len(mesh.pair), float)
    for e, x in z:
        pulses[e] = x
    if len(set(mesh.port[pulses != 0])) > 1:
        raise ValueError("noncommuting setting")
    return pulses


def exact(gains, cycles, z):
    # Each z is the exact binary64 number at the stated seam, in radians.
    phi = phase(z)
    y = [arb(1) / 3, arb(1) / 3, arb(-1) / 2, arb(-1) / 2]
    angle = [[arb(c * a) for a in phi.tolist()] for c in RAY]
    electric = [[arb(0)] * len(phi) for _ in RAY]
    for transfers in gains.tolist():
        new = [row.copy() for row in electric]
        for edge, g in enumerate(transfers):
            if g:
                for k in range(4):
                    new[k][edge] += g * y[k]
        for ring in cycles:
            vals = [
                sum(a[e] if sign == 1 else -a[e] for e, sign in ring).sin()
                for a in angle
            ]
            avg = (vals[0] + 2 * vals[1] + vals[2] + vals[3]) / 5
            for row, x in zip(new, vals, strict=True):
                pull = (x - avg) * 2 / len(ring)
                for edge, sign in ring:
                    row[edge] = row[edge] - pull if sign == 1 else row[edge] + pull
        electric = new
        angle = [
            [a + x / 3 for a, x in zip(row, e, strict=True)]
            for row, e in zip(angle, electric, strict=True)
        ]
        yield [a + 2 * b for a, b in zip(electric[0], electric[1], strict=True)]
