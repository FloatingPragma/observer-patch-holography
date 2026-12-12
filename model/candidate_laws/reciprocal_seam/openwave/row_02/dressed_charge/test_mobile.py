"""Independent checks for the four mobile charges and the short-time strict source."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import log, sqrt

import numpy as np
import pytest
from scipy.sparse.csgraph import shortest_path

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import mobile


@pytest.fixture(scope="module")
def graph():
    return mobile.contacts()


def test_kicks_are_exact_gradients_for_the_full_graph(graph):
    adj, centers, arms = graph
    d, edges = mobile.incidence(adj)
    for center, arm in zip(centers, arms, strict=True):
        for i, site in enumerate(arm):
            parent = center if site not in mobile.CHAIN[1:] else arm[i-1]
            below = arm[i:] if site in mobile.CHAIN else [site]
            cut = np.asarray(d[list(below)].sum(axis=0)).ravel()
            k = edges.index(tuple(sorted((site, parent))))
            assert np.count_nonzero(cut) == 1 and abs(cut[k]) == 1
    assert len(edges) == 6789 and d.shape == (5120, 6789)


def test_tuned_gain_and_lower_even_trial():
    # Short-branch amplitude fixes the eigenvalue. Remove it and take the
    # determinant of the length-four Dirichlet matrix in increasing powers of x.
    d0, d1 = np.array([1]), np.array([1])
    for diagonal in ([1, 1], [1, 2], [0, 3]):
        d2 = np.convolve(diagonal, d1)
        d2[:len(d0)] -= d0
        d0, d1 = d1, d2
    np.testing.assert_array_equal(d1, [0, -4, 3, 6])
    assert abs(np.polynomial.polynomial.polyval(mobile.X, d1)) < 1e-14
    assert np.polynomial.polynomial.polyval(1/18, d1) < -0.2
    assert mobile.even_trial(mobile.GAIN) < 0.11466 < mobile.GAIN/2 + 1/4


def test_singlet_and_symmetric_full_swap_action(graph):
    adj, _, arms = graph
    for sign in (-1, 1):
        packet = Counter()
        for word, coeff in zip(product(*arms), mobile.profile(), strict=True):
            for perm in permutations((1, 2, 3)):
                parity = sum(b < a for k, a in enumerate(perm) for b in perm[k+1:])
                packet[(word[0], *(word[j] for j in perm))] = sign**parity * coeff/sqrt(6)
        assert len(packet) == 240
        np.testing.assert_allclose(sum(a*a for a in packet.values()), 1)
        image = Counter()
        for word, coeff in packet.items():
            deep = next((i for i in word if i in mobile.CHAIN), None)
            extra = mobile.CHAIN.index(deep) if deep is not None else 0
            image[word] += coeff*(12 + extra)/36
            for i, seat in enumerate(word):
                for peer in adj[seat]:
                    moved = (*word[:i], peer, *word[i+1:])
                    image[word] += coeff*mobile.GAIN/2
                    image[moved] -= coeff*mobile.GAIN/2
        for word, value in image.items():
            assert abs(value - packet[word]*(1/3 + 2*mobile.GAIN)) < 1e-14


def test_odd_leaf_cost_and_species_exchange():
    # Ordered slots a,b,c. On bridges the leaf flux follows the leaf label.
    words = list(product(range(7), repeat=3))
    odd = np.arange(len(words)).reshape((7, 7, 7))
    ab, ac, bc = (odd.swapaxes(i, j).ravel() for i, j in ((0, 1), (0, 2), (1, 2)))
    identity = np.eye(len(words), dtype=int)
    parity = identity - identity[ab]
    sign = parity - identity[ac] - identity[bc] + identity[ac[bc]] + identity[bc[ac]]
    np.testing.assert_array_equal(2*parity-parity[ac]-parity[bc], parity+sign)
    assert not parity[odd[0, 0, :]].any()
    # A neutral upper at the junction can replace the negative tag in the odd pair.
    negative, upper = parity[odd[5, 0, 4]], parity[odd[4, 0, 5]]
    assert upper @ (negative[ac] + negative[bc]) == 2
    assert not any(words[i][0] == 5 or words[i][1] == 5 for i in np.flatnonzero(upper))


def test_static_and_held_full_return(graph):
    lap, fields, (lo, hi) = mobile.columns(*graph, (5, 1, 2, 3))
    assert 1.0193479352 < lo <= hi < 1.0193479354
    np.testing.assert_array_equal(lap.sum(axis=0), np.zeros(40))
    assert mobile.comparison(lap, fields, mobile.GAIN, 13)[1] < 1e-25
    mean, _, fail, upper = mobile.comparison(lap, fields, 1, 13)
    assert 2.1706 < mean < 2.1707 and 0.4218 < fail < upper < 0.908
    lap, fields, _ = mobile.columns(*graph, (1, 2, 3, 5))
    _, _, fail, upper = mobile.comparison(lap, fields, mobile.GAIN, 15)
    assert 0.409 < fail < upper < 0.794


def test_strict_branch_buffer_and_gain_control(graph):
    adj, _, _ = graph
    d, _ = mobile.incidence(adj)
    distance = shortest_path(abs(d) @ abs(d.T), indices=726, unweighted=True)
    sites = (*mobile.UPPERS, *mobile.REMOTE)
    np.testing.assert_array_equal(distance[list(sites)], [89, 89, 88, 88, 88])
    error, hands = mobile.strict_release(adj, 54)
    assert 0 < error < 1.1e-26
    np.testing.assert_allclose(hands, [0.79746033165, 0.90189221328])
    half = sqrt(log(2400)/(2*32768))
    for n in mobile.DELAYS:
        e1, unit = mobile.strict_release(adj, n)
        e2, control = mobile.strict_release(adj, n, F(1, 2))
        assert max(e1, e2) < 5e-11
        assert abs(unit[1]-control[1]) > 2*half + e1 + e2
    with pytest.raises(ValueError, match="tail"):
        mobile.strict_release(adj, 200)


def test_seeded_hands_and_unknown_gain(graph):
    adj = graph[0]
    for gain, bank, (low, high) in mobile.simulated_counts(adj):
        assert high-low < 0.001714 and low < gain/2 + F(1, 4) < high
        with pytest.raises(ValueError, match="inconsistent"):
            mobile.interval(bank[[0, 2, 1]])
    for value in (0.917, -0.61, 3.75):
        angles = np.array(mobile.DELAYS)*value/3
        axes = np.column_stack((np.cos(angles), np.sin(angles)))
        counts = np.rint(mobile.TRIALS*(1+axes)/2).astype(int)
        lo, hi = mobile.interval(counts)
        assert lo < value < hi
    with pytest.raises(ValueError, match="coherence"):
        mobile.interval(np.full((3, 2), mobile.TRIALS//2))
