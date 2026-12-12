"""Independent sharp-order, stability and information controls."""

from fractions import Fraction as Q
import json
from math import sqrt

import numpy as np
import sympy as sp

from . import read as r


def test_receipt():
    result = json.loads((r.HERE / "record.json").read_bytes())
    assert r.read() == result
    held = list(result["held"].values())
    assert {a["conditional_rejected"] for a in held} == {"1/2"}
    assert [a["both_rejected_and_order_01"] for a in held] == ["3/64", "1/16", "1/25"]
    # A reader told the initial radius can keep a fraction of its clicks.
    # All calibrations have radius zero. The last check starts at 3/5.
    assert (1 - Q(3, 5) ** 2 / 2) * Q(1, 25) == Q(41, 1250)


def test_exchange():
    # Exact unitary rows from the charge-preserving swap, including the i phase.
    swap = sp.Matrix(r.ball.swap().astype(int))
    pulse = ((1 - sp.I) * sp.eye(4) + (1 + sp.I) * swap) / 2 * sp.diag(1, 1, sp.I, sp.I)
    a = pulse[1, :]
    assert (a.H * a).applyfunc(sp.expand) == r.projector([0, 1, -1, 0])
    x, y, z, w = sp.symbols("x y z w", real=True)
    loss = sp.Matrix([[w + z, x - sp.I * y], [x + sp.I * y, w - z]]) / 2
    click = (a * sp.kronecker_product(loss, loss) * a.H)[0]
    assert sp.expand(4 * click) == w**2 - x**2 - y**2 - z**2


def test_finite_errors_and_support():
    # Rebuild the calibration inputs from the three rays, without the block helper.
    dark = []
    for x in ([1, 0], [0, 1], [1, 1]):
        loss = 3 / 8 * np.outer(x, x) / np.dot(x, x)
        sample = np.zeros((4, 4))
        sample[:2, :2] = np.eye(2) / 2 - loss
        sample[2:, 2:] = loss
        dark.append(np.kron(sample, sample))
    bright = np.kron(*([np.diag([1, 1, 3, 3]) / 8] * 2))
    v = np.zeros(16)
    v[11], v[14] = 1 / sqrt(2), -1 / sqrt(2)
    p = np.outer(v, v)
    m = 9 / 64 * (1 - 1 / sqrt(2))
    eig = np.linalg.eigvalsh(sum(dark))
    np.testing.assert_allclose(eig[:2], [0, m], atol=1e-14, rtol=0)
    np.testing.assert_allclose(sum(dark) @ v, 0, atol=1e-14, rtol=0)
    rng = np.random.default_rng(28)
    for angle in (0.001, 0.02, 0.5, 1.0):
        noise = rng.normal(size=16) + 1j * rng.normal(size=16)
        noise -= v * np.vdot(v, noise)
        w = np.cos(angle) * v + np.sin(angle) * noise / np.linalg.norm(noise)
        for gain in (0.9, 1):
            effect = gain * np.outer(w, w.conj())
            eps = max(np.trace(effect @ a).real for a in dark)
            delta = max(0, 9 / 64 - np.trace(effect @ bright).real)
            assert np.linalg.norm(effect - p) ** 2 <= 64 * delta / 9 + 6 * eps / m
    # Two samples from the same trial need not be independent.
    # Pairing each rejected label only with an identical label gives
    # zero for every ray and for the balanced return.
    assert (
        sum(
            (r.projector([0, 1, -1, 0]) @ sp.kronecker_product(x, x)).trace()
            for x in r.DARK[:2]
        )
        == 0
    )
