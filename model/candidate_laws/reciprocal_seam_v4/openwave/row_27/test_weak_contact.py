"""Independent weakened sign correlations and angular sensitivity control."""

from fractions import Fraction as Q
import json

import numpy as np

from . import weak_contact as w


def test_readings():
    r = json.loads(w.OUT.read_bytes())
    assert r == w.read()
    for arm in r["releases"].values():
        for obs in arm["links"]:
            q = np.asarray(obs["weak"]) / w.UNIT
            assert abs(q[:, 0].sum() - 1) < 1e-10
            assert np.max(abs(q[:, 3] - arm["information"] / w.UNIT)) < 5.6e-7
            assert abs(w.estimate(q, float(w.EPS)) - 0.5) < 1e-8
    for point, floor in zip(r["precision"], [0.9976, 0.999976], strict=True):
        delta = Q(point["delta_p"])
        # 4 asin(sqrt(1/2+delta))/pi = 1+2 asin(2 delta)/pi.
        bound = 4 * delta / ((1 - 4 * delta**2) * Q(333, 106))
        assert (1 - bound) / (1 + bound) > floor
    assert 0.00321295 / (1 - 0.9976**2) - 0.16431081 > 0.50
    assert 0.00321295 / (1 - 0.999976**2) - 0.16431081 > 66
    assert 0.99017 < r["assumed_areal_ratio"] < 0.99018 < 0.99 ** (1 / 3)


def test_conditional_operator():
    # Pull back agreement before/after on two sites without a stationary hypothesis.
    identity = np.eye(9)
    s = identity.reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    z = np.diag([1, -1, -1])
    a = np.kron(z, np.eye(3))
    b = np.kron(np.eye(3), z)
    for h in (0.002, 0.2, 1):
        for t in (0.27, 0.7, 1.4):
            u = np.cos(t) * identity + 1j * np.sin(t) * s
            out = 0
            for sign in (-1, 1):
                op = (identity + sign * h * a) / np.sqrt(2 * (1 + h**2))
                out += op @ u.conj().T @ ((identity + sign * b) / 2) @ u @ op
            predicted = np.cos(t) ** 2 * a @ b + np.sin(t) ** 2 * identity
            assert np.max(abs(out - identity / 2 - h * predicted / (1 + h**2))) < 1e-13


def test_retuned_gate():
    o = json.loads(w.OUT.read_bytes())
    rho = w.pc.samples()[1]["B"]
    h = float(w.EPS)
    original = w.pc.b.sr.inputs()[1][0]
    t = (o["assumed_areal_ratio"] - 1) * np.pi / 4
    shifted = np.cos(t) * original + 1j * np.sin(t) * original[w.c.m.SWAPS[0]]
    a = w.branch(rho, 1, 0, original, h)
    b = w.branch(rho, 1, 0, shifted, h)
    effect = (b - a)[:, 2].sum()
    assert effect < -0.0000125
    assert abs(effect - o["shift_in_same_after_if_first_link_rescaled"]) < 1e-12
