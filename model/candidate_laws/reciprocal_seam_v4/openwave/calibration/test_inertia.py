"""Independent dispersion, curvature and finite arrival checks."""

import json
from itertools import combinations
from math import pi
from pathlib import Path

import numpy as np

from ...dynamics import Sector
from ...runner import check
from . import inertia


def test_branches():
    data = inertia.read()
    check(data, json.loads(Path(inertia.__file__).with_suffix(".json").read_bytes()))
    for r in data["tests"]:
        z, _, lam = inertia.study.phases(r["tags"], r["t"])
        assert abs(lam - complex(*r["sweep"])) < 1e-12
        assert abs(z - complex(*r["cell"])) < 1e-12
        assert abs(np.exp(-1j * r["energy"]) - lam) < 1e-12
        assert r["overlap"] > 0.0014


def test_open_sector():
    # Add a guard on each side outside the prepared window. The actual
    # middle reply cannot be changed by mixing across those edges.
    n = 3
    w = n + 4
    edges = [(j, j + 1) for p in (0, 1) for j in range(-1, w) if j % 2 == p]
    edges = [(j + 1, j + 2) for j, _ in edges]
    s = Sector(edges, {j: 4 * int(3 <= j < 6) for j in range(w + 2)}, [0] * len(edges))
    for upper in (True, False):
        r = inertia.readout(n, pi / 6, upper)
        t = r["t"]
        amplitudes = {
            word: inertia.study.amplitude(word, t) for word in combinations(range(w), n)
        }
        sites = [tuple(np.flatnonzero(word) - 1) for word in s.words]
        u = np.array([float(x in amplitudes) for x in sites])
        v = np.array([amplitudes.get(x, 0) for x in sites])
        u /= np.linalg.norm(u)
        v /= np.linalg.norm(v)
        for i, z in enumerate([1, -1, 1j, -1j]):
            initial = u + z * v
            out = s.evolve(2, initial / np.linalg.norm(initial))
            assert abs(abs(out[0]) ** 2 - r["probabilities"][2][i]) < 1e-13


def test_limits():
    k = 0.0001
    for n in (2, 3, 9):
        for upper in (True, False):
            t = inertia.parameter(n, k, upper)
            energy = -np.angle(inertia.study.phases(n, t)[2])
            intercept = 4 * np.arctan(1 / n) if upper else 0
            assert abs((energy - intercept) / k**2 - (-1 if upper else 1) / n) < 1e-7
            a = n * n / 4 + t * t
            b = n * n / 4 + (t - 1) ** 2
            tail = inertia.study.compactness(n, a + b, a * b)[2][0]
            assert (tail > 0.999999) == (not upper)
