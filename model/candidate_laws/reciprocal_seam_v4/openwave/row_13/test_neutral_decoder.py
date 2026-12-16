"""Exact small-size instrument, blind twin and native two-lobe check."""

from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
import pytest

from ...dynamics import Sector
from . import neutral_decoder as nd


@pytest.mark.parametrize("size,m", [(6, 1), (7, 2)])
def test_instrument_on_every_input(size, m):
    subsets = list(combinations(range(size), m))
    dim = len(subsets)
    # Integer numerator of the projector onto the removal kernel.
    if m == 1:
        den = size
        proj = size * np.eye(dim, dtype=int) - 1
        chance_den, score_den = size - 1, size
    else:
        incidence = np.array([[int(i in s) for s in subsets] for i in range(size)])
        inv = 2 * (size - 1) * np.eye(size, dtype=int) - 1
        den = 2 * (size - 1) * (size - 2)
        proj = den * np.eye(dim, dtype=int) - incidence.T @ inv @ incidence
        chance_den, score_den = size * (size - 2), den // 2
    np.testing.assert_array_equal(proj @ proj, den * proj)
    raw = np.zeros_like(proj)
    scored = np.zeros((dim, dim, dim), dtype=int)
    for odd in combinations(combinations(range(size), 2), m):
        if len(set().union(*odd)) != 2 * m:
            continue
        v = np.zeros(dim, dtype=int)
        for bits in product((0, 1), repeat=m):
            occupied = tuple(sorted(edge[t] for edge, t in zip(odd, bits, strict=True)))
            v[subsets.index(occupied)] = (-1) ** sum(bits)
        effect = np.outer(v, v)
        raw += effect
        weights = [nd.score(size, odd, s) * score_den for s in subsets]
        assert sum(weights) == score_den and all(x.denominator == 1 for x in weights)
        scored += np.array(weights, dtype=int)[:, None, None] * effect
    gain = nd.gain(size, m)
    factor = gain.numerator * chance_den * 2**m
    np.testing.assert_array_equal(raw * den * gain.denominator, factor * proj)
    for k, mat in enumerate(scored):
        np.testing.assert_array_equal(
            mat * den**2 * gain.denominator,
            factor * score_den * np.outer(proj[k], proj[k]),
        )


def test_half_guide_twins():
    # On a definite charge layout the two normalized U waves have
    # complementary sharp reports. Every odd rate is identical.
    size = 448
    left = (np.arange(size) < size // 2).astype(int)
    right = 1 - left
    assert left @ left == right @ right == size // 2
    assert left @ right == 0
    odd = (left[:, None] - left[None, :]) ** 2
    np.testing.assert_array_equal(odd, (right[:, None] - right[None, :]) ** 2)
    assert np.triu(odd).sum() == size**2 // 4
    # Every accepted pair has one endpoint on each side.
    assert sum(nd.score(size, [(0, 447)], (i,)) for i in range(224)) == nd.F(1, 2)


@pytest.mark.parametrize("entry", [0, -3])
def test_crossing_with_a_charged_spectator(entry):
    # Small native subproblem retains every incident path reaching 442-443
    # on B9. Other branches may encounter the spectator on the right.
    edges = [(j, j + 1) for j in range(436, 449)]
    stock = dict.fromkeys(range(436, 450), 0)
    stock.update({440: 4, 447: 1})
    s = Sector(edges, stock, [entry + int(i >= 447) for i, _ in edges])
    pilot, carrier = (np.array([436 + w.index(lab) for w in s.words]) for lab in (4, 1))
    state = np.zeros((len(s.words), 2), complex)
    for arm, sign in enumerate((1, -1)):
        phase = sign * (1 + 1j) / np.sqrt(2)
        for i, z in zip((440, 441, 445, 446), (1, -1, phase, -phase), strict=True):
            state[(pilot == i) & (carrier == 447), arm] = z / 2
    _, slots, _ = nd.chart()
    for t in range(9):
        active = [j for j, (i, _) in enumerate(edges) if slots[i] == t % 7]
        h = s._generator(active)
        # A price reading combines all vectors at one eigenvalue. Splitting
        # degeneracies arbitrarily would introduce an extra detector.
        prices, basis = np.linalg.eigh(h)
        starts = np.r_[0, np.flatnonzero(np.diff(prices) > 1e-11) + 1]
        law = np.add.reduceat(abs(basis.T @ state) ** 2, starts, axis=0)
        assert np.allclose(law[:, 0], law[:, 1], rtol=0, atol=2e-11)
        state = expm(-1j * h) @ state
        prob = abs(state) ** 2
        charges = np.array([np.bincount(carrier, weights=w) for w in prob.T])
        assert np.allclose(charges[0], charges[1], rtol=0, atol=5e-13)
        left = prob[pilot <= 442].sum(axis=0)
        if t < 8:
            assert np.allclose(left, 0.5, rtol=0, atol=5e-13)
    assert np.allclose(
        left, 15 / 32 + np.array([1, -1]) * np.sqrt(2) / 16, rtol=0, atol=5e-13
    )


def test_record():
    record = nd.receipt()
    assert record == json.loads(Path(nd.__file__).with_suffix(".json").read_text())
    assert record["links_439_to_454"] == "CDCBABCDBADCBABC"
    assert record["N"]["absolute_bias_upper_billionths"] < 67_000_000
    assert record["P"]["absolute_bias_upper_billionths"] < 95_000_000
    assert record["B9_upper_left_trillionths"] == {
        "plus": 557138347648,
        "minus": 380361652352,
        "relative_phase_erased": 468750000000,
    }
