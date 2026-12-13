"""Independent direct rotations with the exterior field sum fully retained."""

import json
from math import pi, cos, sin
from pathlib import Path

import numpy as np

from . import arms
from ...runner import check

DATA = json.loads(Path(arms.__file__).with_suffix(".json").read_bytes())


def matrix(x, y):
    e = np.array([[-2, -2, -2], [2, -2, -2], [2, 2, -2], [2, 2, 2]]) + [x, 0, y]
    internal = (e**2).sum(axis=1) / 108
    exterior = (4 * (1 + x) ** 2 + 5 * (y - 1) ** 2) / 108
    g = pi / 4

    def layer(indices):
        m = np.diag(np.exp(-1j * internal))
        for a in indices:
            z = (internal[a + 1] - internal[a]) / 2
            w = np.hypot(g, z)
            h = np.array([[-z, -g], [-g, z]])
            m[a : a + 2, a : a + 2] = np.exp(-1j * (internal[a] + z + g)) * (
                cos(w) * np.eye(2) - 1j * sin(w) * h / w
            )
        return m

    u = layer([0, 2]) @ layer([1])
    vals, b = np.linalg.eig(u)
    v = b[:, np.argmin(-np.angle(vals))]
    v *= np.exp(-1j * np.angle(v[0]))
    return u * np.exp(-2j * exterior), v


def test_quadratures():
    check(arms.read(), DATA)
    for y, name in [(1, "positive"), (-1, "negative")]:
        plus, b = matrix(1, y)
        minus, a = matrix(-1, y)
        for n in [1, 16]:
            z = np.vdot(
                np.linalg.matrix_power(minus, n) @ a,
                np.linalg.matrix_power(plus, n) @ b,
            )
            old = np.vdot(a, b)
            expected = (1 + np.array([old.real, old.imag, z.real, z.imag])) / 2
            r = DATA["meters"][str(n)]
            for branch in ["registered", "spoof"]:
                np.testing.assert_allclose(
                    r[branch][name], expected, atol=1e-11, rtol=0
                )
            assert abs(r["park_spoof"]["rate"] - r["spoof"]["rate"]) < 1e-11


def test_resolution():
    # Phase error for eight complex readings, including the parked comparison.
    err = 8 * np.arcsin(2 * np.sqrt(2) * 0.008 / 0.9)
    assert err < 0.21 < abs(DATA["expected"] * 16) / 2
