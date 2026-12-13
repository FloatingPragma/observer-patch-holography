"""Audit charge, motion, and the receiving overlap on the open thirty-slot tree."""

from itertools import product
from math import comb, sqrt

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.special import jv

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_flight as f


def test_cut_bookkeeping_and_launched_sector():
    for launched in range(2):
        for d in product(range(13), range(13), range(3), range(3), range(2), range(2)):
            if sum(d) != 10+launched:
                continue
            a, h, c, z, y = f.fluxes(d, launched)
            # On the C-X spur three incoming colour thirds are fixed.
            backing = np.array([0, 0, 6, 9, 9, 9])
            charge = backing-3*np.array(d)
            charge[2] -= 3*(2-launched)
            np.testing.assert_array_equal(charge, [a+h+z, -a+c+y, -h, -c-3, -z, -y])
    probability, v = f.source()
    np.testing.assert_allclose(v, f.threshold.arm("line")[1], atol=1e-14)
    expected = comb(27, 9)/comb(30, 10)*(1+1/sqrt(5))/48*11/192*(1+7*sqrt(2)/10)/8
    assert abs(probability-expected) < 1e-16
    assert abs(v@f.threshold.generator()@v-(5-sqrt(10)/2)) < 1e-13


def independent():
    """Only edges incident to a single can change its triple."""
    neighbours = [set() for _ in range(30)]
    for i, j in f.p.CENTRE+f.EXTRA+f.p.BRIDGES:
        neighbours[i].add(j)
        neighbours[j].add(i)
    index = {tuple(row): k for k, row in enumerate(f.WORDS)}
    rows, cols = [], []
    for pos, (i, j, k) in enumerate(index):
        for a in (i, j, k):
            for b in neighbours[a]:
                # Count a U,L interchange once, from U. L,L gives no change.
                if a != i and b in (i, j, k):
                    continue

                def dest(x):
                    return b if x == a else a if x == b else x

                rows.append(pos)
                cols.append(index[dest(i), *sorted((dest(j), dest(k)))])
    graph = coo_matrix((np.full(len(rows), -.5), (rows, cols)),
                       (len(index), len(index))).tocsr()
    graph.setdiag(-graph.sum(axis=1).A.ravel())
    return graph


def test_reversed_propagation_with_independent_polynomial():
    h = independent()
    assert (h-f.generator()).nnz == 0
    # Degree <= 18. Expand exp(-it K) on [0,18] from the B end.
    assert h.diagonal().max() <= 9
    step = h/9-eye(h.shape[0])
    x = 9*f.TIME
    a = f.lift(1, f.star.basis())
    b = step@a
    terms = np.arange(2049)
    coeff = 2*(-1j)**(terms % 4)*jv(terms, x)
    result = a*coeff[0]/2+b*coeff[1]
    for weight in coeff[2:]:
        a, b = b, 2*(step@b)-a
        result += weight*b
    back = f.lift(0, f.star.basis()).T@(np.exp(-1j*x)*result)
    expected = f.lift(1, f.star.basis()).T@f.flight()
    np.testing.assert_allclose(back.T, expected, atol=1e-11, rtol=0)


def test_load_and_charge_from_whole_distributions():
    for m in range(28):
        probs = np.array([f.fillings(m, j) for j in range(10)])
        mean = m/3
        assert abs(probs.sum()-1) < 1e-14
        assert abs(probs@np.arange(10)-mean) < 1e-14
        assert abs(probs@(np.arange(10)-mean)**2-2*m*(27-m)/(9*26)) < 1e-14
    r = f.run()
    full, stopped = r["full"], r["one"]
    assert full["centre"][0] > .25
    assert full["charge"][0] > full["load"][1]
    assert full["all_right"][0] > full["recovered"][1] > .002
    assert full["original"][0] > .00018
    assert stopped["angular"][2:] == [0, 0] and stopped["charge"][0] > .04
    for panel in full, stopped:
        assert sum(panel["angular"]) == f.TRIALS
        assert np.sum(panel["counts"]) == panel["prepared"]
    v = f.packet()
    for key, x in (("load", f.CENTRE), ("charge", f.NEGATIVE)):
        assert full[key][0] <= abs(v)**2@x <= full[key][1]
    assert abs(r["energy"][0]-r["energy"][1]) < 1e-10
    assert r["parked_field"][0]-r["parked_field"][1] > .43
    assert r["two_bases"]["fidelity_lower"] > .85
    assert r["copied"]["fidelity_lower"] < .26
