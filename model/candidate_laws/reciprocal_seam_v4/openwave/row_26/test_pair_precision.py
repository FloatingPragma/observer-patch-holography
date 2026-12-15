"""Independent error propagation from the individual probabilities of pair_ruler."""

from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

import numpy as np

DATA = json.loads(Path(__file__).with_name("pair_ruler.json").read_bytes())
B = Q(1, 243)
STEP = Q(1, 128)
ROOT2, ROOT12 = Q("1.414214"), Q("3.464102")


def test_norms_and_regions():
    # These dyadic matrices have exact binary64 sums of products.
    z = np.asarray(DATA["impulse_real"]) + 1j * np.asarray(DATA["impulse_imag"])
    assert z.shape == (9, 6, 6) and DATA["amplitude_denominator"] == 256
    assert np.max(abs(z)) <= 256
    assert np.all(z @ z.swapaxes(1, 2).conj() == np.eye(6) * 256**2)
    j = np.arange(1, 4)
    x = np.arange(-5, 6, 2)
    weights = 6 * np.maximum(4 * j[:, None] ** 2 - x**2, 0)
    assert np.array_equal(
        weights,
        j[:, None]
        * json.loads(Path(__file__).with_name("six_radii.json").read_bytes())[
            "tickets"
        ],
    )
    assert np.array_equal(weights.sum(1), 4 * np.array([9, 66, 219]))
    for name, row in DATA["readings"].items():
        # Per unit step the signed matrix is this integer matrix divided by 12.
        change = np.array(row["signed_input_times_1536"])
        assert STEP * 1536 == 12
        assert np.array_equal(change, change.T) and not np.any(change.diagonal())
        value = dict(uniform=0, even_inner=2).get(name, -2)
        assert np.all(change.sum(1) == value)
        assert np.all(abs(change).sum(1) == abs(value))
        prediction = weights @ np.array(row["density_per_step_times_12"])
        assert np.array_equal(
            prediction, 4 * np.array(row["moments_per_step_times_12"])
        )


def test_direct_discriminator_and_two_separate_arms():
    assert DATA["chart"]["holders"][2:4] == [290, 481]
    # Raw X,X and Y,X settings. All other holders must report 1.
    for name, change in [("outer", 0), ("inner", -2), ("even_inner", 2)]:
        row = DATA["readings"][name]
        rho = Q(row["signed_input_times_1536"][2][3], 1536)
        assert rho == Q(change, 1536)
        eps = Q("1e-8")
        for quad in (rho, Q(0)):
            inferred = 0
            for i, j in product((-1, 1), repeat=2):
                reference = Q(1, 729)
                trial = reference + i * j * quad / 2
                if i == j == 1 and quad == rho:
                    assert trial == reference + Q(change, 3072)
                # Opposite, detector-dependent errors on the two probabilities.
                inferred += (
                    i * j * ((trial + i * j * eps) - (reference - i * j * eps)) / 2
                )
            assert inferred - quad == 4 * eps


def budget(eps):
    assert ROOT2**2 > 2 and ROOT12**2 > 12
    assert eps < B and 2 * eps < Q(1, 36)
    # h = 2 P(agreement) - 1. Ratio error at the registered half turn.
    x = 6 * eps / (Q(2, 3) - 2 * eps)
    assert x < 1
    angle = x / (2 * (1 - x**2))  # arcsin x <= x / (1-x²)
    impulse = 3 * ROOT12 * eps / (B - eps)
    source = 5 * 4 * ROOT2 * eps / STEP
    dose = (
        4
        * ROOT2
        * ((1 + impulse) ** 2 * source + (2 * impulse + impulse**2 + angle) / 6)
    )
    return angle, impulse, source, dose


def test_sufficient_budgets():
    angle, impulse, source, dose = budget(Q("1e-8"))
    assert angle < Q("4.51e-8")
    assert impulse < Q(".00002526") and source < Q(".00003621")
    assert 16 * angle + impulse < Q(".000027")
    assert dose < Q(".000253")
    factors = (9, 66, 219)
    for factor, bound in zip(factors, (".00228", ".0167", ".0553"), strict=True):
        assert factor * dose < Q(bound)
    # Nominal separation per moment, including an error on each arm.
    outer, inner = [
        DATA["readings"][n]["moments_per_step_times_12"] for n in ("outer", "inner")
    ]
    for a, b, factor in zip(outer, inner, factors, strict=True):
        assert 2 * factor * budget(Q("7.45e-8"))[-1] < Q(abs(a - b), 12)
    assert 2 * 66 * budget(Q("7.5e-8"))[-1] > Q(1, 4)
