"""Check the root, recover both pair readings and compare the full supported operators."""

from fractions import Fraction as F
import json
from math import factorial

import numpy as np
from scipy.linalg import expm

from . import patch_charge as m


def test_exact_slope_bracket():
    # 0 < s < 1. All the arguments of exp below have magnitude below two.
    lo = F(377964473009227, 10**15)
    hi = lo + F(1, 10**15)
    assert 7 * lo**2 < 1 < 7 * hi**2

    def value(s, r):
        def e(x):
            assert abs(x) < 2
            return sum(x**k / factorial(k) for k in range(25))

        a, b = (1 - r) / 2, (1 + r) / 2
        return (
            16 * (a * e(r * s) + b * e(-r * s))
            - 10
            - 8 * (b * e((r - 1) * s) + a * e((-r - 1) * s))
        )

    # exp remainder times the sum of absolute coefficients. |d/dr| < 400
    # by the product rule, since exp is below 8 and exp inputs have slopes < 1.
    error = 24 * 8 * 2**25 / F(factorial(25)) + 400 * (hi - lo)
    start = F(5500725326, 10**10)
    assert value(start, lo) < -error and value(start + F(1, 10**10), lo) > error
    assert abs(m.gap(0, True)) < 1e-14


def test_entire_supported_response():
    eye = np.eye(27)
    ids = np.arange(27).reshape(3, 3, 3)
    a, b = [eye[ids.swapaxes(i, i + 1).ravel()] for i in (1, 0)]
    P = eye - (eye - a - b - a @ b @ a + a @ b + b @ a) / 6
    Q = (7 * eye - 3 * (a + b) - a @ b @ a - 1j * (b @ a - a @ b)) / 14
    s, w = m.prepare()
    rho = P @ expm(-2 * s * Q)
    rho /= np.trace(rho)
    u, v = [(eye + 1j * t) / np.sqrt(2) for t in (a, b)]
    f = v @ u
    np.testing.assert_allclose(f @ rho @ f.conj().T, rho, atol=1e-14)
    np.testing.assert_allclose(
        [
            m.a.mean(rho, p * rank)
            for p, rank in zip(m.d.branches(f / f[0, 0]), m.RANKS, strict=True)
        ],
        w,
        atol=1e-14,
        rtol=0,
    )
    alt = w + 0.1 * np.array([m.R, -m.HIGH, m.LOW])
    rival = sum(x * z for x, z in zip(alt, m.d.branches(f / f[0, 0]), strict=True))
    effects = []
    for j, transform in enumerate((eye, u, f)):
        pair = m.a.pair(transform @ rho @ transform.conj().T, j % 2)
        for link in (0, 1):
            np.testing.assert_allclose(
                m.a.pair(transform @ (rho - rival) @ transform.conj().T, link),
                0,
                atol=1e-14,
            )
        effects.append(
            transform.conj().T @ m.a.lift(-m.a.hermitian_log(pair), j % 2) @ transform
        )
    k = -m.a.hermitian_log(rho + eye - P)
    response = P @ (k - 2 * (2 * effects[0] + 3 * effects[1] + 2 * effects[2]) / 7) @ P
    np.testing.assert_allclose(
        response, P * np.trace(response) / 26, atol=1e-13, rtol=0
    )


def test_held_records():
    r = m.run()
    m.d.check(r, json.loads(m.OUT.read_bytes()))
    x, y = r["reference"], r["same_pairs"]
    assert abs(x["predicted_end_match"] - x["measured_end_match"]) < 1e-13
    assert abs(x["predicted_end_match"] - y["predicted_end_match"]) < 1e-13
    assert 0.22 < x["odd"] - 4e-4 < x["odd"] + 4e-4 < 0.23
    assert 1 / (0.22 * (1 - 0.22)) < 6
    assert (1 + 4 * (1 + 0.75 * 2 * 6)) * 1e-4 < 0.0042
    assert abs(x["repeat_at_16"] - y["repeat_at_16"]) < 1e-13
    assert y["measured_end_match"] - x["measured_end_match"] > 2 * 0.014
    assert y["discrepancy"][0] > 0.339
    assert max(abs(v) for v in x["discrepancy"]) < 1e-13
    trial = r["coherent_trial"]
    assert abs(trial["timed"] - trial["triple"]) < 1e-13
    assert trial["simultaneous"] - trial["triple"] > 0.078
    assert 2 * trial["simultaneous"] * 512 * 1e-5 < 0.006
