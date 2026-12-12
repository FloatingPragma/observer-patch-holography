"""Check the receiver bounds against finite matrices with an extra readable bit."""

from fractions import Fraction as F
import math

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.experiments.compact_charge.measure import (
    UNIT,
    HERE,
    compare,
    gram,
    matches,
    run,
    source_data,
)


def entropy(a):
    p = np.linalg.eigvalsh(a)
    return -sum(x * math.log(x) for x in p if x > 1e-14)


def logm(a):
    w, v = np.linalg.eigh(a)
    return (v * np.log(w)) @ v.T


def between(x, interval):
    return interval[0] <= x * UNIT <= interval[1]


def test_receipt():
    assert matches(HERE / "comparison.json", run())


def test_duplicate_copies():
    pairs, _, _ = source_data()
    assert gram(pairs) == {"6": "3/8", "7": "199/42"}
    pairs[1][8][0][6] += 1
    with pytest.raises(AssertionError):
        gram(pairs)


@pytest.mark.parametrize(
    "e0,e1", [(0.5, 0.5), (0.031, 0.969), (0.81, 0.07), (0.98, 0.78)]
)
def test_extension(e0, e1):
    # Extra records with identical, symmetric or asymmetric conditional noise.
    # Equal arm entropy is needed to read the information slope as entropy slope.
    ref = compare({"6": "3/8", "7": "199/42"})
    mu = F(3, 8) / math.sqrt(5) + F(199, 42) / math.sqrt(203 / 36)
    v = np.array([math.exp(-mu / 2), math.sqrt(-math.expm1(-mu))])
    a = np.kron(np.diag([1, 0]), np.diag([e0, 1 - e0]))
    b = np.kron(np.outer(v, v), np.diag([e1, 1 - e1]))
    rho = (3 * a + b) / 4
    alt = (a + 3 * b) / 4
    s = np.trace((a - b) @ logm(rho)) + entropy(a) - entropy(b)
    assert ref["lower"][0] <= s * UNIT <= ref["upper"][1]
    if abs(entropy(a) - entropy(b)) < 1e-12:
        div = np.trace(alt @ (logm(alt) - logm(rho)))
        assert abs(2 * div - s) < 1e-12
        assert ref["local_slope"][0] <= s * UNIT <= ref["label_slope"][1]
    else:
        assert abs(2 * np.trace(alt @ (logm(alt) - logm(rho))) - s) > 1e-5
    if e0 == e1:
        assert between(s, ref["local_slope"])


def test_radius_and_boundary_budget():
    # A positive compact source passes. A flat positive reading fails.
    a, b = F(5), F(10)
    for M, moment in [(2, 0), (2, 7), (5, 29)]:
        assert b * (a * M - moment / a) <= a * (b * M - moment / b)
    assert b * 1 > a * 1
    out = compare({"7": "7/2"})
    assert out["min_common_error_at_double_radius"][0] > UNIT * 0.246
    assert out["reverse_slope"][1] < 0 < out["local_slope"][0]
    assert "ratio" not in compare({"7": "1/56"})
    with pytest.raises(ValueError):
        compare({"7": "-1"})
