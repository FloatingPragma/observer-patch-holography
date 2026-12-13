"""Independent local reductions and distinct phase and detuning controls."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...runner import check
from ...research.tie_code.study import signed, Q
from . import price


def test_saved():
    check(
        price.read(), json.loads(Path(price.__file__).with_suffix(".json").read_bytes())
    )


def test_end_pair_overlap():
    n, p = signed(0), signed(1)
    assert set(n).isdisjoint(p)
    dot = 0
    for w, a in n.items():
        other = w[:-1] + (4,)
        if other in p:
            assert w[-1] == 5 and sum(Q[i] for i in w[:6]) == 1
            dot += a * p[other]
    assert 9 * dot == -2 * 7776


def test_residual_and_phase():
    g, chi = pi / 4, 1 / 108
    for extra in (0, 0.01, -18 * chi):
        d = 9 * chi + extra
        h = np.diag([0, d]) + g * np.array([[1, -1], [-1, 1]])
        u = expm(-1j * h)
        z = -2 / 9 * u[1, 0].conjugate() * u[1, 1]
        p, q = price.predict(g, chi, extra)
        assert abs(z - complex(*q)) < 1e-14
        assert abs(9 * g * z.real / p - d) < 1e-13
        assert abs(abs(z) - 2 * sqrt(p * (1 - p)) / 9) < 1e-14
        reverse = complex(*price.predict(g, chi, -d - 9 * chi)[1])
        assert abs(z / reverse - np.exp(1j * np.angle(z / reverse))) < 1e-13
