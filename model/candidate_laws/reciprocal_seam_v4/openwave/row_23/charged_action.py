"""Charged pair action through a displaced occupied bond. All trials count."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import pair_kick as p

OUT = Path(__file__).with_suffix(".json")
ROOTS = np.exp(2j * np.pi * np.arange(7) / 7)
PITCH = np.pi * np.array([0, 1 / 3, 1 / 2, 2 / 3, 1])
CASES = ("native", "extra", "moved", "dephase")


def coefficients():
    pilot = json.loads(p.OUT.read_bytes())
    g = np.arcsin(np.sqrt(json.loads(p.c.OUT.read_bytes())["neutral"]))
    left, right = [p.c.increments(a, g) for a in pilot["cases"][0]["sharp"]]
    d = (left[0] - right[0]) / 2
    np.testing.assert_allclose([*left, *right], [d, d, -d, -d], atol=1e-12, rtol=0)
    h = np.hypot(g, d / 2)
    u, t = np.cos(h) - 1j * d / 2 * np.sinc(h / np.pi), 1j * g * np.sinc(h / np.pi)
    return np.exp(1j * (d - 2 * g)) * t**4 / u**2


def experiment(s, pairs, case):
    ids = [pairs.index((x, x + 1)) for x in range(11)]
    i, j = ids[::2], ids[1::2]
    gates = []
    for layer, bonds in zip(s.layers, [i, j], strict=True):
        h = s._generator(layer)
        if case == "extra":
            h[bonds, bonds] += np.pi / 2
        gates.append(expm(-1j * h))
    a, b = gates
    if case == "moved":
        # Explicit extra control within the doubly occupied B subspace.
        b[j[:4]] = b[[j[1], j[0], j[3], j[2]]]
    sweep = b @ a
    launches = np.zeros((len(pairs), len(PITCH)), complex)
    launches[i[1:4]] = np.exp(1j * np.outer([-1, 0, 1], PITCH)) / np.sqrt(3)
    first = sweep @ launches
    # Fresh matched trials: all three stops must see a within-cell pair,
    # last at the specified central pair. No conditional renormalization.
    direct = abs((sweep[i[2], i] @ sweep[np.ix_(i, i)] @ first[i])) ** 2
    rates = []
    for z in ROOTS:
        y = first.copy()
        y[i] *= z
        y = a @ y
        # Two histories only in the unread-projector control.
        contact = np.zeros_like(y)
        contact[j] = y[j]
        total = 0
        for arm in [y - contact, contact] if case == "dephase" else [y]:
            arm[j] *= z.conjugate()
            arm = b @ arm
            arm[i] *= z
            total += abs(sweep[i[2]] @ arm) ** 2
        rates.append(total)
    return [
        dict(direct=r, terminal=x.tolist())
        for r, x in zip(direct, np.array(rates).T, strict=True)
    ]


def ratio(row):
    return np.mean(ROOTS**3 * row["terminal"]) / row["direct"]


def read():
    s, pairs, _ = p.guide(p.c.waves.wiring(False), 0)
    return dict(
        manifest_sha256=p.c.waves.step.PIN,
        pilot_sha256=sha256(p.OUT.read_bytes()).hexdigest(),
        holders=p.PATH,
        pitches=[p.ports(1 / np.sqrt(3), np.exp(1j * k) / np.sqrt(3)) for k in PITCH],
        records={case: experiment(s, pairs, case) for case in CASES},
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
