"""Independent weak-selector matrices and whole-graph checks on the paired leaves."""

from itertools import product

import numpy as np
import pytest
from scipy import sparse

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import fork, fork_probe as p


def test_whole_graph():
    w = p.enrollment()
    potentials, _, _ = fork.background(w)
    phi = potentials[:, 0]
    rows, slots = np.where(w["enrolled"])
    cols = w["peers"][rows, slots]
    bonds = list(zip(rows, cols))
    base = phi[rows]-phi[cols]

    def gauss(path):
        actual = np.zeros(len(phi))
        actual[list(p.SUPPORT)] = 1
        actual[list(p.OWNERS)] = [CHARGE_THIRDS[s] for s in path.stocks]
        f = base.copy()
        for (i, j), kick in zip(p.EDGES, path.writes, strict=True):
            if kick:
                a, b = p.OWNERS[i], p.OWNERS[j]
                f[bonds.index((a, b))] += kick
                f[bonds.index((b, a))] -= kick
        np.testing.assert_allclose(np.bincount(rows, f, minlength=len(phi)), actual, atol=1e-10)
        return f

    # Compare every sharp ending on the full enrollment. Any subsequent
    # exterior curl contribution has zero divergence and vanishes on both leaves.
    loaded = p.apply(p.select(p.birth(), 1, p.U), p.OUT)
    neutral, _ = p.transfer(loaded, 7)
    returned, _ = p.transfer(neutral, 7)
    for (_, initial), (_, last) in zip(loaded, returned, strict=True):
        assert not any(initial.exterior)
        assert tuple(e for e in last.exterior if e) == (
            tuple((k, 3) for k in p.OUT)+tuple((k, -3) for k in p.IN))
        field = gauss(initial)
        np.testing.assert_allclose((field@field-base@base)/72, .25, atol=1e-12)
        np.testing.assert_array_equal(field, gauss(last))
    for _, arm in neutral:
        assert arm.stocks[-1] == p.L
        gauss(arm)
    with pytest.raises(ValueError, match="exterior"):
        p.overlap(loaded, returned)


def test_free_generator():
    w = p.enrollment()
    rows, slots = np.where(w["enrolled"])
    cols = w["peers"][rows, slots]
    use = (rows >= 12) & (cols >= 12)
    graph = sparse.csr_matrix((np.ones(use.sum()), (rows[use], cols[use])),
                              shape=(w["owners"],)*2)
    lap = sparse.csgraph.laplacian(graph)
    odd = np.zeros(w["owners"])
    odd[p.A], odd[p.B] = 1, -1
    even = abs(odd)
    np.testing.assert_array_equal(lap @ odd, odd)
    assert (lap @ even)[p.HUB] == -2
    for donor, gap in ((p.U, .25), (p.L, 0.)):
        ready = p.apply(p.select(p.birth(), 1, donor), p.OUT)
        for gain in (.5, 1.):
            _, energy = p.dwell(ready, 3, gain)
            np.testing.assert_array_equal(gain/2*(lap@odd)+gap*odd, energy*odd)
        with pytest.raises(ValueError, match="odd"):
            p.dwell(p.apply(p.select(p.birth(), -1, donor), p.OUT), 3)


def operators():
    words = list(product((0, p.U, p.L), repeat=3))
    eye = np.eye(len(words))
    swaps = []
    for i in (1, 2):
        matrix = []
        for word in words:
            out = list(word)
            out[i], out[0] = out[0], out[i]
            matrix.append(eye[words.index(tuple(out))])
        swaps.append(np.array(matrix).T)
    cost = np.array([int(p.L in word[1:]) for word in words])
    return words, swaps, cost


def test_coherent_current():
    words, (a, b), cost = operators()
    strict = (np.array([int(x == (p.U, 0, p.L))-int(x == (p.L, 0, p.U))
                        for x in words])/np.sqrt(2))
    field = np.diag(np.exp(-1j*cost/12))
    selector = field@(a+b)/2
    hub = np.diag([int(x[0] != 0) for x in words])
    prepared = selector@field@a@field@b@field@strict
    for n in (0, 1, 18, 37):
        current = np.linalg.matrix_power(field, n) @ prepared
        minus = (field/2-hub@selector)@current/2
        expected = np.linalg.norm(minus)**2
        for coin in (0, 1):
            panel = p.coherent(p.birth(coin), n)
            assert panel["accepted"] == pytest.approx(1/8)
            assert panel["minus"] == pytest.approx(expected*8)
            assert panel["minus"] == pytest.approx(np.cos((1+n)/24)**2)
            assert p.coherent(p.birth(coin), n, recorded=True)["minus"] == pytest.approx(.5)


def test_which_leaf_and_failures():
    for coin in (0, 1):
        for hub in (p.U, p.L):
            loaded = p.select(p.birth(coin), 1, hub)
            assert p.parity(loaded) == pytest.approx(1)
            for history in loaded:
                assert p.parity([history]) == pytest.approx(.5)
            unbalanced = p.select(p.birth(coin, balance=False), 1, hub)
            assert p.parity(unbalanced) == pytest.approx(np.cos(1/12)**2)
    result = p.run()
    assert sum(row["probability"] for row in result["loader"]) == pytest.approx(1)
    for row in result["loader"]:
        assert row["probability"] == pytest.approx(1/4)
        assert row["odd"] == pytest.approx((1+row["sign"])/2)
    for trial in result["probes"]:
        assert trial["joint"] == pytest.approx(1/16)
        assert trial["returned_odd"] == pytest.approx(1)
        for direction in ("up", "down"):
            outcomes = trial[direction]["outcomes"]
            assert len(outcomes) == 4
            for row in outcomes:
                assert row["probability"] == pytest.approx(1/4)
                if row["center"]:
                    assert row["odd"] == pytest.approx((1+row["sign"])/2)
    assert result["logical_exchange"]["success"] == pytest.approx(1/16)
    np.testing.assert_allclose(result["logical_exchange"]["minus"], [0, .5, 0, 1], atol=1e-14)
    np.testing.assert_allclose(result["spin_control"]["single_loss"], [1, 1])
    assert result["spin_control"]["returned_minus"] == pytest.approx(1)
    assert result["spin_control"]["enrolled_distances"] == [[0, 62, 47], [62, 0, 74], [47, 74, 0]]
    assert result["spin_control"]["center_permutations"] == [(0, 1, 2)]
