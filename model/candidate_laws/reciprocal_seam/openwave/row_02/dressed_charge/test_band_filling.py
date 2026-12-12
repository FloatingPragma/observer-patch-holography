"""Cross-check the filled-band loss and explicitly release a support colour."""

from itertools import combinations

import numpy as np
import pytest
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    band_filling as band,
)


@pytest.mark.parametrize("gain", (1, .5))
def test_contact_against_direct_swaps_and_free_determinants(gain):
    pairs = list(combinations(range(8), 2))
    support = np.array([1, 1, -1, 1, 2, 1, -1, 2])
    np.testing.assert_array_equal(band.release_lowers(8, [4]), support)
    h = np.zeros((28, 28))
    for i, pair in enumerate(pairs):
        labels = np.array([5 if x in pair else 4 for x in range(8)])
        flux = np.cumsum(support-3*(labels == 5))[:-1]
        h[i, i] = (flux @ flux)/36
        for j in range(7):
            moved = labels.copy()
            moved[j:j+2] = labels[j:j+2][::-1]
            h[i, i] += gain/2
            h[i, pairs.index(tuple(np.flatnonzero(moved == 5)))] -= gain/2
    same = np.array([x >= 4 or y < 4 for x, y in pairs])
    initial = np.eye(28)[pairs.index((3, 4))]
    scores = []
    contact = np.diag([gain if y == x+1 else 0 for x, y in pairs])
    for op in (h, h+contact):
        vals, vecs = np.linalg.eigh(op)
        evolved = vecs @ (np.exp(-5j*vals)*(vecs.T @ initial))
        scores.append(np.linalg.norm(evolved[same])**2)
    one = np.diag(gain+(-1.)**np.arange(8)/24)
    one[0, 0] -= gain/2
    one[-1, -1] -= gain/2
    one -= gain/2*(np.eye(8, k=1)+np.eye(8, k=-1))
    columns = expm_multiply(-5j*one, np.eye(8)[:, 3:5])
    scores.append(sum(abs(np.linalg.det(columns[p]))**2 for p in np.array(pairs)[same]))
    np.testing.assert_allclose(scores, list(map(float, band.collision(gain))), rtol=0, atol=1e-12)
    assert abs(scores[0]-scores[2]) > .05
    assert (scores[0] > scores[1]) == (gain == 1)


@pytest.mark.parametrize("gain", (1, .5))
def test_band_return_and_rank_obstruction(gain):
    for m in (8, 12, 16):
        for matched in (True, False):
            charges = band.supports(m, matched)
            j = np.arange(m-1)
            assert charges.sum() == 3*m//2
            baseline = 1 + j % 2 + 3*(j//2)
            np.testing.assert_array_equal(np.cumsum(charges)[:-1], baseline + (0 if matched else j % 2))
            # Both moves cross cut 2 with no touching pair at either endpoint.
            pairs = np.array([[*range(rank), pos, *range(5, 5+m//2-1-rank)]
                              for rank in (0, 1) for pos in (2, 3)])
            _, residual, _ = band.diagonals(m, pairs, gain, charges)
            assert residual[3]-residual[2] == residual[1]-residual[0]-36
            spread, score = band.comparison(m, gain, matched)
            assert spread > .22 and .63 < score < .96
            if m == 16 and matched:
                expected = .6362213 if gain == 1 else .8425732
                assert abs(score-expected) < 1e-6


def mobile_panel(gain):
    """Eight arm sites followed by owner 2669. Track the colour wherever it goes."""
    m = 8
    support = band.supports(m, True)
    sites, state, _ = band.filled(m, gain)
    words = [tuple(1 if i == c else 5 if i in lower else 4 for i in range(m+1))
             for c in range(m+1) for lower in combinations(range(m+1), m//2) if c not in lower]
    rank = {w: i for i, w in enumerate(words)}

    def flux(word):
        charges = [CHARGE_THIRDS[x] for x in word]
        support[0] = charges[-1]
        assert sum(charges[:-1])+sum(support) == 0
        return [*np.cumsum(charges[:-1]+support)[:-1], -charges[-1]]

    edges = [(s, s+1) for s in range(m-1)] + [(0, m)]
    h = sparse.lil_matrix((len(words),)*2)
    for i, w in enumerate(words):
        field = flux(w)
        h[i, i] = sum(x*x for x in field)/36
        for edge, (a, b) in enumerate(edges):
            t = swap_term(w[a], w[b], field[edge])
            v = list(w)
            v[a], v[b] = t.left, t.right
            moved = field.copy()
            moved[edge] = t.flux
            assert moved == flux(v)
            h[i, i] += gain/2
            h[rank[tuple(v)], i] -= gain/2
    h = h.tocsr()
    assert (h-h.T).nnz == 0
    launch = [rank[tuple(5 if i in p else 4 for i in range(m)) + (1,)] for p in sites]
    result = expm_multiply(-1j*h/3, np.eye(len(words))[:, launch])
    moved = result[[w[-1] != 1 for w in words]]
    return np.linalg.svd(moved, compute_uv=False)[-1]**2, np.linalg.norm(moved @ state)**2


@pytest.mark.parametrize("gain", (1, .5))
def test_colour_departure_for_all_arm_inputs(gain):
    least, filled = mobile_panel(gain)
    assert 0 < float(band.mobile_bound(gain)) <= least <= filled < .03
