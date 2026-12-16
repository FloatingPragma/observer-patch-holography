"""Read the scalar entropy response with one or more binary flags per mode."""

import json
from math import pi
from pathlib import Path

import numpy as np

from ..row_26 import current_ball as ball

OUT = Path(__file__).with_suffix(".json")
BITS = (1, 2, 3, 4)
LEVELS = (4, 6, 8, 10)
X = np.array([[0.0, 1.0], [1.0, 0.0]])
Y = np.array([[0.0, -1j], [1j, 0.0]])


def weight(mean, m):
    # Thermal residue entropy derivative. m>=2, beta>0 on this panel.
    q = mean / (1 + mean)
    tail = q**m
    ratio = m * m * q ** (m - 1) / ((1 + mean) ** 2 * (1 - tail) ** 2)
    return -np.log(q) * (1 - ratio)


def panel(j):
    mass, n, mono, dipole, _ = ball.mode_data(j)
    rows = []
    for bits in BITS:
        m = 2**bits
        w = weight(n, m)
        rows.append(
            dict(
                bits=bits,
                slope=float(w @ (mono + dipole)),
                scalar=float(w @ mono),
                constant=float(w @ mass),
            )
        )
    return dict(level=j, modes=4 * len(n), records=rows)


def commutator(t):
    def rotate(op):
        return np.cos(t)[:, None, None] * np.eye(2) + 1j * np.sin(t)[:, None, None] * op

    x, y = rotate(X), rotate(Y)
    return x @ y @ x.conj().transpose(0, 2, 1) @ y.conj().transpose(0, 2, 1)


def shear(q, k, r):
    # Simulate repeated pairs of four linear kicks, with a finite oscillator
    # cutoff used only for the numerical check. The analytic proof needs none.
    v, u = np.linalg.eigh(q)
    t = v * np.sqrt(k / (8 * r))
    op = np.linalg.matrix_power(commutator(t) @ commutator(-t), r)
    return np.einsum("il,lab,jl->aibj", u, op, u.conj(), optimize=True).reshape(
        (2 * len(q),) * 2
    )


def flag(q, p, bit, r):
    t = pi / 2 ** (bit + 1)
    a = shear(q, np.tan(t / 2), r)
    b = shear(p, np.sin(t), r)
    return (a @ b @ a).reshape(2, len(q), 2, len(q)).sum(axis=2) / 2


def detector(d, r, bits=2, second=True):
    # Each column is an independent sharp number input. No read of that
    # number enters the schedule or the flag phase.
    lower = np.diag(np.sqrt(np.arange(1.0, d)), 1)
    q = (lower + lower.T) / np.sqrt(2.0)
    p = (lower - lower.T) / (1j * np.sqrt(2.0))
    if not second:
        p = q
    history = {0: np.eye(d)[:, :4]}
    for bit in range(bits):
        plus, minus = flag(q, p, bit, r)
        current = {}
        for low, memory in history.items():
            phase = np.exp(-1j * pi * (low + 0.5) / (2**bit))
            for b in (0, 1):
                current[low + b * 2**bit] = (plus + (-1) ** b * phase * minus) @ memory
        history = current
    return np.array([np.sum(abs(history[j]) ** 2, axis=0) for j in range(2**bits)])


def check(d, r):
    p = detector(d, r)
    return dict(
        cutoff=d,
        rounds=r,
        frequencies=p.tolist(),
        max_wrong=float(np.max(1 - np.diag(p))),
    )


def report():
    return dict(
        ideal=ball.LIMIT,
        predicted=[ball.LIMIT * (1 - 2.0 ** (-3 * b)) for b in BITS],
        finite_bins=[panel(j) for j in LEVELS],
        simulations=[check(d, r) for d in (48, 80) for r in (4, 16, 64, 256)],
        same_quadrature=detector(80, 256, second=False).tolist(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
