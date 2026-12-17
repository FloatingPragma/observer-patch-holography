"""Independent one-trial and equal-volume checks using the terminal letters."""

import json
from fractions import Fraction as F
from math import asin, cos, log, sin
from pathlib import Path

import numpy as np
from scipy.stats import entropy

from ..journey.test_readings import assert_same
from . import balls
from . import tangent as t


def test_law_and_receiver():
    stored = json.loads(Path(__file__).with_name("tangent.json").read_text())
    assert_same(t.run(), stored)
    q, r = F(1, 2), F(3, 4)
    _, prob, _, edge, _ = t.counts(q, 0, 0, r)
    # Independently enumerate the 16 arm/sign choices and 32 private draws.
    routed = sum((k * row for k, row in zip([8, 7, 1], t.ROUTER, strict=True)))
    assert routed.tolist() == [8 * w for w in t.WORDS]
    fine = [p / w for p, w in zip(prob, t.WORDS, strict=True) for _ in range(w)]
    assert fine == [F(1, 64)] * 64
    assert edge == F(75, 32)
    for row in stored["records"]:
        assert (
            abs(row["observed_edge_bits"] - float(edge + F(row["edge_change_bits"])))
            < 0.002
        )
        assert sum(row["public"]) == t.N
        assert [sum(group) for group in row["outside_completions"]] == row["public"]
    assert stored["records"][1]["unused_bits"] == "1/128"
    assert stored["records"][2]["unused_bits"] == "25/2048"
    assert stored["records"][3]["unused_bits"] == "1/512"
    assert stored["records"][4]["unused_bits"] == "0"


def public(q, z):
    return np.array([1 - q, q * (1 + z) / 2, q * (1 - z) / 2]) @ t.ROUTER / 32


def test_at_equal_volume():
    def compare(chi):
        z = sin(chi)
        q = balls.matched(z)
        return np.array([1 - q, entropy(public(q, z)), q * z * z])

    step = 1e-6
    chi = asin(0.75)
    dp, ds, da = compare(chi + step) - compare(chi - step)
    assert abs(ds / dp - log(2) * balls.weight(chi)) < 1e-8
    assert abs((ds + log(2) * da) / dp) < 1e-8
    assert abs(ds / dp - log(2) * 9 / 32) > 0.12


def test_equal_radius_rotation_and_bound():
    q, r = 0.5, 0.75
    initial = public(q, r)
    for theta in (0.1, 0.01, 0.001):
        z = r * cos(theta)
        distance = 2 * r * (r - z)
        current = public(q, z)
        gap = entropy(current) - entropy(initial)
        assert gap > q * (log(2) - 0.5) * distance
        assert abs(gap - q * log(2) * distance + entropy(current, initial)) < 1e-14

    # Pairwise projective measurements and an arbitrary stochastic
    # postprocessing including the blank. Its Fisher information cannot grow.
    rng = np.random.default_rng(202)
    for _ in range(30):
        axes = rng.normal(size=(12, 3))
        axes /= np.linalg.norm(axes, axis=1)[:, None]
        axes = np.vstack([axes, -axes])
        prob = np.r_[q * (1 + r * axes[:, 2]) / len(axes), 1 - q]
        vel = np.r_[q * axes[:, 0] / len(axes), 0]
        router = rng.dirichlet(np.ones(7), size=len(prob))
        fisher = sum(vel**2 / prob)
        mixed = sum((vel @ router) ** 2 / (prob @ router))
        assert mixed <= fisher <= q
        assert 2 * log(2) * q - fisher > 0


def test_radial_curvature_is_negative():
    # Independent use of the derivative of V and the three grouped weights.
    r, q = 0.75, 0.5
    chi = asin(r)
    v = 3 * balls.cap(chi) * cos(chi) / (4 * q * r * r)
    base = public(q, r)
    slopes = (
        np.array([1, -(1 + r) / 2 + q * v / 2, -(1 - r) / 2 - q * v / 2])
        @ t.ROUTER
        / 32
    )
    probs = np.add.reduceat(base, [0, 6, 9])
    grouped = np.add.reduceat(slopes, [0, 6, 9])
    np.testing.assert_allclose(probs, [3 / 4, 3 / 32, 5 / 32])
    np.testing.assert_allclose(grouped, [-1 / 4 + v / 4, 3 / 16, 1 / 16 - v / 4])
    coarse = (grouped**2 / probs).sum()
    fine = (slopes**2 / base).sum()
    assert abs(2 * log(2) * q * v**2 - coarse + 0.174820299) < 1e-8
    assert abs(2 * log(2) * q * v**2 - fine + 3.446665058) < 1e-8

    def generalized(z):
        q = balls.matched(z)
        return entropy(public(q, z)) + log(2) * q * z * z

    h = 0.0001
    diff = generalized(r + h) - 2 * generalized(r) + generalized(r - h)
    assert abs(diff * (v / h) ** 2 + 3.446665058) < 1e-5
