"""Read the entropy slope of the actual survey word table from local returns."""

from functools import lru_cache
from itertools import permutations
import numpy as np
import sympy as sp

from . import one_visit, return_modes as r, survey_kernel as s

ET = 1 / 512


def turn(u, j):
    y = u.reshape((3,) * 7)
    return ((y + 1j * y.swapaxes(j, j + 1)) / (1 + 1j)).reshape(729, 3)


@lru_cache(maxsize=2)
def histograms(start):
    """Use all six slots and all 186 preparation frames. No averaging of word labels."""
    weight = np.array(list(map(float, s.reference()[0])))
    assert weight[-1] > 0.0025
    modes = s.modes()
    if start == "A":
        for j in (0, 2, 4):
            modes = turn(modes, j)
    p = np.zeros((4, 729)) + weight[-1] / 729
    frames = list(r.m.e.frames())
    assert len(frames) == 186
    for k, basis in enumerate(one_visit.bases()):
        for u, rate in frames:
            pair = basis.conj().T @ u
            z = np.kron(np.kron(pair, pair), pair)
            # Apply z on each group of three holders, separately on the three modes.
            y = modes.T.reshape(3, 27, 27)
            a = (z @ y @ z.T).reshape(3, 729)
            p[k] += rate * (weight[:3] @ abs(a) ** 2)
    assert p.min() > 3.56e-6
    np.testing.assert_allclose(p.sum(1), 1, rtol=0, atol=1e-14)
    # Check the independently contracted interior histogram in each basis.
    interior = s.full_reference(start)
    for v, row in zip(one_visit.bases(), p, strict=True):
        pair = np.kron(v, v)
        z = np.kron(pair, pair)
        marginal = row.reshape(3, 81, 3).sum(axis=(0, 2))
        np.testing.assert_allclose(
            marginal, (z.conj().T @ interior @ z).diagonal(), rtol=0, atol=1e-15
        )
    return p


def product_words():
    # Conditional on the mixture label, one common permutation on all holders.
    return sum(
        np.prod(r.TYPES[:, perm][:, r.SIX], axis=2).T for perm in permutations(range(3))
    )


def entropy(p):
    assert min(p) > 0 and abs(sum(p) - 1) < 1e-13
    return -np.log(p) @ p


def test_same_background():
    assert len(r.TYPES) == 7
    np.testing.assert_allclose(
        histograms("A")[0], histograms("B")[0], atol=1e-15, rtol=0
    )


def test_full_word_and_independent_reading():
    nums = product_words()
    bins, multiplicity = r.bins()
    kinds = list(map(tuple, r.TYPES))
    idx = np.array([kinds.index(tuple(h)) for h in r.patterns(r.SIX)])
    values = np.array(sp.diag(*multiplicity).inv() * bins, float)
    np.testing.assert_allclose(nums / 6**7, values[idx], rtol=0, atol=1e-16)
    for start, schedule, last, target, finite, rawlast in (
        (
            "A",
            "other",
            7,
            [0.000397733414, 0.000060772228],
            [7.72818e-7, 1.18446e-7],
            sp.Rational(-1291, 2364899328),
        ),
        (
            "B",
            "one",
            6,
            [0.004600079287, 0.000791344914],
            [8.897401e-6, 1.539988e-6],
            sp.Rational(1201, 134381568),
        ),
    ):
        a, b = r.arms(start)
        assert sum(a) == sum(b)
        diff = nums @ np.array(a - b, dtype=np.int64).ravel()
        # An exact zero after omitting any one of the six ordered holders.
        for j in range(6):
            assert not np.any(diff.reshape((3,) * 6).sum(axis=j))
        signed = diff / (int(sum(a)) * 6**7)
        assert np.abs(signed).sum() < 0.031
        assert min(0.0025 / 729 - ET * abs(signed)) > 2.9e-6
        direction = (a - b) / sum(a)
        for k in range(1, last):
            assert (r.readings()[start + str(k)] * direction)[0] == 0
        assert (r.readings()[start + str(last)] * direction)[0] == rawlast
        inv = bins * r.matrix(schedule).inv()
        rates = r.matrix(schedule) * direction
        y = histograms(start)
        for i, (p, gain) in enumerate(((y[0], 1), (y.mean(0), 0.25))):
            delta = signed * gain
            slope = -np.log(p) @ delta
            assert abs(slope - target[i]) < 1e-12
            assert abs(entropy(p + ET * delta) - entropy(p) - finite[i]) < 1e-12
            assert entropy(p - ET * delta) < entropy(p)
            costs = np.array([-np.log(p[idx == j]).mean() for j in range(7)])
            # The local reconstruction sees only the sector averages of the logs.
            coeff = gain * costs @ np.array(inv, float)
            assert abs(coeff @ np.array(rates, float).ravel() - slope) < 1e-11
            if i == 0:
                assert np.abs(coeff[1:]).sum() < (7779 if start == "B" else 9688)
                late = costs @ np.array(bins * r.matrix("later").inv(), float)
                assert np.abs(late[1:]).sum() < 504
                assert (
                    abs(
                        late @ np.array(r.matrix("later") * direction, float).ravel()
                        - slope
                    )
                    < 1e-12
                )
            for sign in (-1, 1):
                predicted = (
                    gain
                    * np.array(inv * rates, float).ravel()[idx]
                    / np.array(multiplicity, float).ravel()[idx]
                )
                np.testing.assert_allclose(
                    p + sign * ET * predicted, p + sign * ET * delta, atol=1e-16, rtol=0
                )


def test_orientation_control():
    # Without the common random permutation all return probabilities agree
    # with the permuted protocol, but the A direction now has reversed sign
    # on pooling over the four possible measurement bases.
    a, b = r.arms("A")
    d = np.prod(r.TYPES[:, r.SIX], axis=2).T @ np.array(a - b, dtype=np.int64).ravel()
    delta = d / (int(sum(a)) * 6**6)
    p = histograms("A").mean(0)
    assert abs(-np.log(p) @ delta / 4 + 0.000106623962) < 1e-12
