"""Control the three scalar barriers and independently integrate the order test."""

import json
import sys
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import conditional_repair as cr


def test_certificate_and_control_margins():
    result = cr.colour()
    assert result["margins"] == {
        "diagonal": F(29, 6000),
        "one_pair": F(11, 7500),
        "row": F(3, 2500),
    }
    assert result["repair_gap_at_unit_rate_per_link"] == F(25, 57)
    assert result["physical_gap_lower_in_electric_units"] == F(1, 4)
    assert cr.square()["physical_gap_upper_in_electric_units"] == 24
    for control in (cr.colour(F(1, 15)), cr.colour(shared=2)):
        assert not control["certified"]
        assert "physical_gap_lower_in_electric_units" not in control
    # Equality gives no first-contact contradiction.
    assert not cr.box(1, F(1, 16), 0, 0, F(1, 8), F(1, 8), F(1, 8))["certified"]
    assert json.loads(
        (ROOT / "receipts" / "conditional_repair.json").read_text()
    ) == json.loads(json.dumps(cr.report(), default=str))


@pytest.mark.parametrize("side", (3, 4, 5))
def test_periodic_square_hypotheses(side):
    links, pairs = Counter(), Counter()
    for start in product(range(side), repeat=3):

        def step(i, start=start):
            return tuple((x + (j == i)) % side for j, x in enumerate(start))

        for i, j in combinations(range(3), 2):
            square = sorted(((start, i), (step(i), j), (step(j), i), (start, j)))
            assert len(set(square)) == 4
            links.update(square)
            pairs.update(combinations(square, 2))
    assert set(links.values()) == {4}
    assert set(pairs.values()) == {1}


def test_clock_and_resolution():
    delta = F(1, 10**13)
    assert cr.growth(delta, 0, 100) == F(1, 10**22)
    assert cr.growth(delta, delta / 8, 200, 2) == cr.growth(delta, 0, 100) / 2
    assert cr.growth(delta, delta / 4, 100) == cr.growth(delta, delta, 200) == 0
    for x in (-1, 0.0625, True):
        with pytest.raises(ValueError):
            cr.colour(x)
    with pytest.raises(ValueError):
        cr.growth(delta, 0, 1, 0)
    with pytest.raises(ValueError):
        cr.colour(z=F(9, 10))
    with pytest.raises(ValueError):
        cr.colour(shared=5)


def square_ground(b, cutoff):
    # Truncate only the active square, for a check independent of the proof.
    labels = [(p, n - p) for n in range(cutoff + 1) for p in range(n + 1)]
    casimir = [(p * p + q * q + p * q) / 3 + p + q for p, q in labels]
    fund = np.zeros((len(labels), len(labels)))
    for j, (p, q) in enumerate(labels):
        for nxt in ((p + 1, q), (p - 1, q + 1), (p, q - 1)):
            if nxt in labels:
                fund[labels.index(nxt), j] = 1
    w = (fund + fund.T) / 6
    h = np.diag(4 * np.array(casimir) + b) - b * w
    energies, vectors = np.linalg.eigh(h)
    v = vectors[:, 0]
    mean = v @ w @ v
    return labels, v, mean, energies[1] - energies[0]


def angular_rule(labels, v):
    # Squared Weyl numerator of the finite character expansion. The grid
    # resolves the frequencies of its density times two matrix entries.
    width = 4 * max(p + q for p, q in labels) + 17
    angles = np.array(list(product(range(width), repeat=2)))
    angles = np.column_stack([angles, -angles.sum(axis=1)])
    diagonal = np.exp(2j * np.pi * angles / width)
    numerator = np.zeros(len(diagonal), complex)
    for (p, q), coef in zip(labels, v, strict=True):
        numerator += coef * np.linalg.det(
            diagonal[:, :, None] ** np.array([p + q + 2, q + 1, 0])
        )
    weights = abs(numerator) ** 2 / (6 * width**2)
    np.testing.assert_allclose(weights.sum(), 1, atol=1e-13, rtol=0)
    return diagonal, weights


@pytest.mark.parametrize("b", (0.0, 1 / 32, 1 / 16))
def test_active_square_order_by_two_independent_representations(b):
    labels, vec, mean, gap = square_ground(b, 5)
    assert 1 / 4 <= gap <= 24
    assert abs(square_ground(b, 7)[2] - mean) < 1e-13
    a, weights = angular_rule(labels, vec)
    # A Haar inactive B needs only its second moments here. In a basis
    # diagonalizing A, the three diagonal entries are enough. Average over
    # centre times the clock and shift matrices, whose matrix elements
    # have exactly the Haar first and second moments by orthogonality.
    root = np.exp(2j * np.pi / 3)
    bs = np.array(
        [
            root ** (k + j * np.arange(3)) if shift == 0 else np.zeros(3)
            for k, j, shift in product(range(3), repeat=3)
        ]
    )
    outer = a[:, None, :] * bs[None, :, :]
    w = outer.real.mean(axis=2)
    # Replace the private link with B fixed, then the shared link at fixed AB.
    mean_matrix = weights @ a
    private = weights @ w
    both = (mean_matrix.conj() * outer * mean_matrix).real.mean(axis=2)
    # Reverse order fixes AB in the first step.
    variance = weights @ (w**2).mean(axis=1)
    contrast = weights @ ((private - both) ** 2).mean(axis=1)
    np.testing.assert_allclose(variance, 1 / 18, atol=1e-13, rtol=0)
    relative = np.sqrt(contrast / variance)
    assert abs(relative - mean * np.sqrt(1 - mean**2)) < 1e-13
    if b:
        assert b / 108 < mean < 1 / 12 and relative > b / 110
    else:
        assert relative < 1e-13


def test_distant_change_and_active_control():
    estimate = cr.spatial_control()
    assert estimate["correlation_variation_prefactor"] == 25
    assert estimate["local_mean_change_lower"] == F(1, 1728)
    # Separate integer comparison for the rational cutoff on the distant square.
    upper = estimate["remote_mean_change_upper"]
    assert upper * (12 * 81 * 26**512) > 10000 * 25**512
    assert upper < F(2, 10**8)
