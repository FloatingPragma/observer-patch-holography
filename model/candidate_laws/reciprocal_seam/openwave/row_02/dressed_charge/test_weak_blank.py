"""Independent sharp cuts, weak raising and lowering, and exchange controls."""

from itertools import combinations

import numpy as np
import pytest
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import eigsh

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_blank as w


def operators(m):
    """Enumerate lower sets and use prefix Gauss sums without the arm builder."""
    k = m//2
    words = list(map(frozenset, combinations(range(m), k)))
    index = {x: j for j, x in enumerate(words)}
    higher = {frozenset(x): j for j, x in enumerate(combinations(range(m), k-1))}
    raising = lil_matrix((len(higher), len(words)), dtype=int)
    exchange = lil_matrix((len(words), len(words)), dtype=int)
    costs = []
    for j, word in enumerate(words):
        charges = [1+i%2-3*int(i in word) for i in range(m)]
        cuts = np.cumsum(charges)
        assert cuts[-1] == 0
        costs.append(cuts @ cuts)
        for i in word:
            raising[higher[word-{i}], j] = 1
            for other in (i-1, i+1):
                if 0 <= other < m and other not in word:
                    exchange[j, j] += 1
                    exchange[j, index[word-{i}|{other}]] -= 1
    return words, index, raising.tocsr(), exchange.tocsr(), np.array(costs)


@pytest.mark.parametrize("m,count", [(8, 14), (12, 108)])
def test_no_stationary_singlet_and_exchange_only_control(m, count):
    words, index, raising, exchange, costs = operators(m)
    complement = [index[frozenset(range(m))-x] for x in words]
    same = np.flatnonzero(costs[complement] == costs)
    assert len(same) == count
    # Each surviving word has a raising or lowering output that no other
    # survivor can give. Check the individual integer coefficients.
    both = []
    for op in (raising, raising[:, complement]):
        kept = op[:, same]
        rows = np.asarray(kept.sum(axis=1)).ravel() == 1
        both.append(np.asarray(kept[rows].sum(axis=0)).ravel())
    assert np.all(both[0]+both[1] > 0)
    # Without the electric term the entire kernel is invariant. The normalized
    # projector onto that kernel is then a stationary weak-singlet control.
    j2 = raising.T @ raising
    assert (exchange @ j2 - j2 @ exchange).nnz == 0
    reference = w.singlet(np.array([[int(i in word) for i in range(m)] for word in words]))
    assert np.linalg.norm(raising @ reference) == 0
    assert np.linalg.norm(raising @ (costs*reference)) > 0


@pytest.mark.parametrize("m,gain", [(8, 1.), (8, .5), (12, 1.), (12, .5)])
def test_pair_probabilities_and_casimir(m, gain):
    words, index, raising, exchange, costs = operators(m)
    report = w.panel(m, gain)
    h = exchange*(gain/2)
    h.setdiag(h.diagonal()+costs/36)
    assert 36*abs(h).sum(axis=1).max() == pytest.approx(report["maximum_row_36"])
    assert report["maximum_row_36"] <= (268 if m == 8 else 420)
    energies, vectors = eigsh(h, k=1, which="SA", v0=np.arange(1., len(words)+1))
    psi = vectors[:, 0]
    assert abs(report["ground_energy"]-energies[0]) < 1e-11
    sharp = frozenset(i for i, x in enumerate(w.source.WORDS[m][0]) if x == "1")
    assert report["joint_ground_weight"] == pytest.approx(psi[index[sharp]]**2/2)
    j2 = np.linalg.norm(raising @ psi)**2
    assert j2 > m/2
    assert abs(j2 - (m*(m+2)/4-m*(m-1)*report["odd"])) < 1e-10
    sites = w.source.A[:m]
    assert len(report["pairs"]) == m*(m-1)//2
    for pair in report["pairs"]:
        i, j = map(sites.index, pair["owners"])
        flip = [index[x^{i, j}] if (i in x) != (j in x) else index[x] for x in words]
        assert abs(pair["ground"]-(1-psi @ psi[flip])/2) < 1e-12
        assert pair["singlet"] == pytest.approx(1 if i//2 == j//2 else .25)
