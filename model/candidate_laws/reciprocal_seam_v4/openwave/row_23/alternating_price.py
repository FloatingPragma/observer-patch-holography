"""Two independent local probe memories, alternating on one charged contact."""

from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import mutual_price as m

OUT = Path(__file__).with_suffix(".json")
UNIT = m.b.UNIT
SLOTS = (2, 3, 4, 2048)
SPACING = (1, 3, 5)
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
ONE = np.eye(2)
OBS = [np.kron(a, b) for a, b in ((X, X), (Y, Z), (X, Z), (X, ONE), (Y, ONE))]


def visits(h, spacing, slots):
    """Return low/high amplitudes by control word. Leading home pad is a common phase."""
    _, basis = np.linalg.eigh(h[0])
    home, b, a = [basis.T @ expm(-1j * price) @ basis for price in h[:3]]
    wait = np.linalg.matrix_power(home, spacing - 1)
    arms = []
    for i, j in product((0, 1), repeat=2):
        first = wait @ (a if i else home)
        second = wait @ (b if j else home)
        out = np.linalg.matrix_power(second @ first, slots // 2)[:, 0]
        arms.append(first @ out if slots % 2 else out)
    return np.array(arms)


def report(arms):
    """Calibrate local phases with the other probe locked home, then score every shot."""
    ref = np.array([np.vdot(arms[0], arms[k]) for k in (2, 1)])
    ports = (1 + np.column_stack((ref.real, ref.imag))) / 2
    a, b = np.exp(-1j * np.angle(ref))
    aligned = np.array([1, b, a, a * b])[:, None] * arms
    rho = aligned @ aligned.conj().T / 4
    plus = [(1 + np.trace(op @ rho).real) / 2 for op in OBS]
    high = np.mean(abs(arms[:, 1]) ** 2)
    return dict(ports=m.b.rates(ports), plus=m.b.rates(plus), high=m.b.rates(high))


def scores(row):
    xx, yz, xz, xa, ya = 2 * np.array(row["plus"]) / UNIT - 1
    mean, cross = xa + 1j * ya, xz + 1j * yz
    return np.array(
        [
            xx,
            yz,
            xx + abs(yz),
            np.angle((mean - cross) / (mean + cross)),
            row["high"] / UNIT,
        ]
    )


def read():
    chart, links = m.b.wiring()
    home = m.chamber(-1, 4)[0]
    early = [abs(expm(-1j * k * home)[1, 0]) ** 2 for k in (1, 2)]
    rows = []
    for length in m.ROUTES:
        h = m.chamber(-1, length)
        for slots, spacing in product(SLOTS, SPACING):
            if slots != SLOTS[-1] and length != 4:
                continue
            rows.append(
                dict(
                    length=length,
                    slots=slots,
                    spacing=spacing,
                    **report(visits(h, spacing, slots)),
                )
            )
    return dict(
        chart=chart,
        path=m.b.PATH,
        priority=[links[e] for e in m.b.EDGES],
        unit=UNIT,
        home=m.b.rates(early),
        rows=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
