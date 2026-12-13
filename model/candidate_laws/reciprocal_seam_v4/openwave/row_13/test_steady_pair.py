"""Resolve two stationary modes and price every independent division."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.sparse import eye, kron

from . import continuous_split as c
from . import steady_pair as s


DATA = json.loads(Path(s.__file__).with_suffix(".json").read_bytes())


def test_lines_and_launch():
    s.verify(s.read(), DATA)
    data, v = s.source()
    assert DATA["indices"] == [916, 1179] and DATA["unit"] == 10**9
    assert np.linalg.norm(v.conj().T @ v - np.eye(2)) < 1e-11
    # Propagate using the original motion gates, independently of calendar.
    x = v.copy().reshape(-1, 5, 2)
    turns = [(np.eye(5) + a - 1j * (np.eye(5) - a)) / 2 for a in s.p.e.projection()[0]]
    phase = np.exp(-1j * (data[3] ** 2).sum(1) / 108)
    for layer in s.LAYERS:
        x *= phase[:, None, None]
        for k in layer:
            s.p.e.m.gate(k, data, turns)(x)
    z = np.diag(v.conj().T @ x.reshape(-1, 2))
    assert np.linalg.norm(v * z - x.reshape(-1, 2)) < 1e-10
    q = 2 * np.asarray(DATA["return_ports"]) / s.UNIT - 1
    assert np.max(abs(q[:, 0] + 1j * q[:, 1] - z)) < 2e-9
    assert np.max(abs(-np.angle(z) - [1.99608559, 1.76280140])) < 1e-8
    # Full-residual allowance and projected gap in a reflection block.
    assert np.sqrt(2) * 1.11e-10 / 0.0003 + 1e-8 < 6e-7
    assert (0.000186 - 2e-7) / np.hypot(1, 0.271) > 0.00017
    # A single signed seed reaches both lines. The design is exploratory.
    assert np.all(
        np.sqrt(np.asarray(DATA["seed"]) / s.UNIT - 1e-9) - 1e-6 > [0.0055, 0.015]
    )
    arms = 65536
    assert 2 / (arms * (0.00017 - 1e-7)) < 0.18
    assert (1 - arms * 1e-7) ** 14 * 0.0055 > 0.004
    assert 0.18**14 < 4e-11
    assert (0.004 / np.sqrt(2) - 4e-11) ** 2 > 7e-6


def form(rates):
    a, b, x, y = np.asarray(rates) / s.UNIT
    z = (x - (a + b) / 2) - 1j * (y - (a + b) / 2)
    return np.array([[a, z], [z.conjugate(), b]])


def test_compressed_bounds():
    # Rate error includes 2.1e-6 for the two-column subspace calibration.
    err = 4 * 3e-6
    d = 32 * form(DATA["duration"])
    work = 32 * (form(DATA["end"]) - form(DATA["start"]))
    assert np.linalg.eigvalsh(d)[-1] + 32 * err < 3.093
    assert np.linalg.eigvalsh(d)[0] - 32 * err > 2.981
    for sign in (-1, 1):
        assert np.linalg.eigvalsh(d + sign * work)[-1] + 96 * err < 3.094
    for row in DATA["tags"]:
        assert np.linalg.eigvalsh(form(row["even"]))[0] - err > 0.785
        assert np.linalg.eigvalsh(form(row["adjacent"]))[0] - err > 0.167
        assert np.linalg.eigvalsh(form(row["split"]))[-1] + err < 0.0222


def half(n, start):
    # Three positives in an alternating tensor, one lower and n-4 uppers.
    words = sorted(
        tuple(1 if i in triple else 5 if i == k else 4 for i in range(n))
        for triple in combinations(range(n), 3)
        for k in range(n)
        if k not in triple
    )
    w = np.array(words)
    cuts = np.cumsum(np.asarray(s.p.e.m.Q)[w], axis=1)
    u = np.eye(len(w))
    d = 0
    for y, layer in enumerate(s.LAYERS):
        h = np.diag((cuts**2).sum(1) / 108)
        for k in layer:
            j = k - start
            if not 0 <= j < n - 1:
                continue
            ix = np.arange(n)
            ix[[j, j + 1]] = ix[[j + 1, j]]
            swap = np.eye(len(w))[[words.index(tuple(row)) for row in w[:, ix]]]
            swap[(w[:, j] == 1) & (w[:, j + 1] == 1)] *= -1
            h += s.G * (np.eye(len(w)) - swap)
        if y == 0:
            a = h
        d = d + u.conj().T @ (h @ u)
        q, b = np.linalg.eigh(h)
        u = ((b * np.exp(-1j * q)) @ b.T) @ u
    return a, d, u


def test_independent():
    for cut in (4, 5, 6):
        sides = []
        for n, start in [(cut, 0), (10 - cut, cut)]:
            a, d, u = half(n, start)
            side = []
            total = 0
            v = np.eye(len(d))
            for j in range(1, 6):
                total = total + v.conj().T @ (d @ v)
                v = u @ v
                work = v.conj().T @ (a @ v) - a
                row = []
                for sign in (-1, 0, 1):
                    h = (total + sign * work) / j
                    z = np.linalg.eigvalsh(h)[0]
                    c.factor(h - (z - 1e-5) * np.eye(len(d)))
                    row.append(z)
                side.append(row)
            sides.append(side)
        minimum = np.sum(sides, axis=0)
        assert minimum[0, 1] - 0.00022 > 3.265
        assert np.min(minimum[2:]) - 0.00022 > 3.57
        # Removing the switch work has a cheaper independent rival at n=1,2.
        if cut == 5:
            assert np.all(minimum[:2, 0] + 0.00022 < [1.55, 2.96])


def test_coherent_alternatives():
    g = s.Guide()
    x = kron(eye(1260), g.det[:, None], format="csr")
    total = 0
    for layer in s.LAYERS:
        total = total + x.conj().T @ (g.generator(layer) @ x)
        x = g.layer(layer) @ x
    c.factor(total.toarray() - 3.728 * np.eye(1260))
    assert 3.728 - c.ALLOWANCE > 3.727
