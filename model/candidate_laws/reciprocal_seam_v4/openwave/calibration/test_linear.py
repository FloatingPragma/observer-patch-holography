"""Check all-stop parity, tilt amplitude and the auxiliary source derivative."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm_frechet

from ...dynamics import Sector
from ...runner import check
from . import linear as ln
from . import screen as s


def test_replies():
    result = ln.read()
    check(result, json.loads(Path(ln.__file__).with_suffix(".json").read_bytes()))
    guide = ln.sector()
    for eps in (1, 1 / 16):
        for n in range(s.N + 1):
            answers = []
            for h in s.PATTERNS.values():

                def difference(t):
                    p = ln.counts(guide, ln.tilt(h), t, eps)
                    return (p[0] - p[1]) @ s.Z @ h

                answers.append(difference(n) / difference(0))
            assert abs(answers[1] - (-1) ** n * answers[0]) < 1e-12
            assert (
                abs(
                    answers[0]
                    - np.cos(n * np.arccos(np.sqrt(7) / 4))
                    * (1 if n % 2 == 0 else 2 / np.sqrt(7))
                )
                < 1e-12
            )


def test_auxiliary_only():
    with pytest.raises(TypeError):
        Sector(((2, 5), (5, 21)), {2: 5, 5: 1, 21: 1}, [-1.5, -1.5])
    out = ln.read()
    g, chi = np.pi / 4, 1 / 108
    for key, h in s.PATTERNS.items():
        w = np.diag(s.Z @ h)
        (a, da), (b, db) = [
            expm_frechet(-1j * g * np.outer(d, d), -2j * chi * w)
            for d in np.diff(np.eye(3), axis=0)
        ]
        t, dt = b @ a, b @ da + db @ a
        np.testing.assert_allclose(
            dt @ s.START, ln.derivative(h, g, chi), atol=1e-14, rtol=0
        )
        dv = np.zeros(3, complex)
        values = []
        for _ in range(s.N):
            dv = t @ dv + dt @ s.START
            values.append(1 + (s.START @ w @ dv).real)
        assert abs(np.mean(values) - out["profiles"][key]["derivative_128"]) < 1e-12
        e = 1e-5
        gains = []
        for sign in [1, -1]:
            _, finite, long, _ = s.trial(e * sign * np.array(h), g, chi)
            gains.append(np.array([(np.trace(w @ r)).real for r in (finite, long)]))
        result = 1 + (gains[0] - gains[1]) / (4 * e)
        np.testing.assert_allclose(
            result,
            [out["profiles"][key][r] for r in ("derivative_128", "derivative_limit")],
            atol=1e-8,
            rtol=0,
        )
