"""Checks against enumerated words and separate field calculations."""

import json
from math import pi

import numpy as np
import pytest

from . import modular_dial as d


def clipped(n, cap, change):
    k = np.arange(cap)
    q = n / (1 + n)
    p = np.r_[q**k / (1 + n), q**cap]
    derivative = p * change * np.r_[k - n, cap] / (n * (1 + n))
    return p, derivative


def test_enumerate_joint_reference_and_projection():
    n, limit, a = map(
        np.array, zip((0.15, 3, -0.3), (1.7, 7, 0.7), (4.2, 5, 0.4), strict=True)
    )
    p, u = np.array([1.0]), np.array([0.0])
    for triple in zip(n, limit, a, strict=True):
        r, t = clipped(*triple)
        p, u = np.kron(p, r), np.kron(p, t) + np.kron(u, r)
    k = -np.log(p)
    k -= k @ p
    np.testing.assert_allclose([p.sum(), u.sum()], [1, 0], atol=1e-14)
    c = p @ k**2
    assert c == pytest.approx(d.variance(n, limit).sum())
    assert k @ u == pytest.approx(d.entropy_weight(n, limit) @ a)
    assert (u / p) @ u == pytest.approx(d.norm2(n, limit, a))
    b = -(k @ u) / c
    loss = p @ (u / p + b * k) ** 2
    assert loss > 0
    for trial in (b - 0.1, b + 0.7):
        assert p @ (u / p + trial * k) ** 2 == pytest.approx(
            loss + c * (trial - b) ** 2
        )


def test_opposite_gaps_from_finite_probabilities():
    bank = d.modes(np.array(d.BAND))
    beta = float(np.log1p(1 / bank.n)[0])
    for m in (0.2, 0.25, 0.4):
        q = d.two_gaps(m)
        finer = d.two_gaps(m, t=2**-16)
        assert q["scalar"]["finite"] > 0 > q["one_gradient"]["finite"]
        for name, r in q.items():
            p = np.array(r["rates"])
            assert p.min() > 0
            np.testing.assert_allclose(p.sum(axis=1), 1)
            assert finer[name]["finite"] == pytest.approx(r["tangent"], rel=9e-5)
            e = 1e-8
            assert abs(r["finite"]) > 4 * e * 64 / (beta * (p[:, :2].min() - e))
    assert d.two_gaps(0.4)["scalar"]["tangent"] == pytest.approx(
        16 * d.two_gaps(0.2)["scalar"]["tangent"]
    )


def test_matter_numerators_and_cost_of_empty_channels():
    old = 0.0
    for j in (2, 4, 6, 8):
        a = d.comparison(j)
        assert a["capacity"] > old
        old = a["capacity"]
        assert a["scalar_nats"] == pytest.approx(d.scalar.counts(j)["joint"])
        assert 0 < a["maxwell_nats"] < d.light.coefficients(j)[0] < 4 * pi * pi / 15
        assert a["scalar_only_kappa"] > a["scalar_kappa"] > a["maxwell_kappa"] > 0
        assert 0.95 < a["scalar_residual_power"] < 1
        assert a["constant_nats"] > 0
    assert 0.993 < a["same_coupling_ratio"] < 0.994
    assert a["capacity"] * a["scalar_kappa"] == pytest.approx(pi**2, rel=1e-5)


def test_receipt():
    record = json.loads(d.OUT.read_bytes())
    run = d.report()
    assert record.keys() == run.keys()
    for j, r in record["levels"].items():
        assert run["levels"][j] == pytest.approx(r)
    for key, r in record["phases"].items():
        for k, q in r.items():
            for name, value in q.items():
                np.testing.assert_allclose(
                    run["phases"][key][k][name], value, atol=1e-12
                )
    for key in record.keys() - {"phases", "levels"}:
        assert record[key] == run[key]
