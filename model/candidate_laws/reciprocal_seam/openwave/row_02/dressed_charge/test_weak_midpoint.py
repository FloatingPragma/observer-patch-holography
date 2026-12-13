"""Independent contractions, position reset and the projected path bound."""

from itertools import permutations

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_midpoint as m


def test_graph_distance_to_a_reversed_flag():
    heights = [0]*12+[10]*12+list(range(1, 10))+[0, 10, 0, 10]

    def distance(u, d):
        return heights[u]-heights[d]-int(heights[u] > heights[d])

    # U or D may move alone, or the two can cross on a single exchange.
    for i, j in m.u.c.EDGES+m.u.EXTRA:
        swap = list(range(37))
        swap[i], swap[j] = j, i
        for u, d in permutations(range(37), 2):
            assert abs(distance(u, d)-distance(swap[u], swap[d])) <= 1

    path = [0, *range(24, 33), 20]
    assert distance(20, 0)-distance(0, 20) == 19
    assert all((i, j) in m.u.c.EDGES for i, j in zip(path, path[1:]))
    for n in (256, 512):
        bound = m.flag_bound(48, n)
        assert 0 < bound < 1e-12
        assert np.isclose(bound/m.flag_bound(48, n*2), 2**36)
    assert m.flag_bound(48, 1) == 1.


def test_shared_load_charge_flag_without_measuring_the_words():
    words, _ = m.u.c.space(37)
    levels = np.array([0]*12+[4]*12+[1]*3+[2]*3+[3]*3+[0, 4, 0, 4])
    v = levels[words]
    q = m.u.c.shift(words, third=True)[:, :4]//3
    n = np.array([((v > i)*[1, 1, 1, 2]).sum(axis=1)-2 for i in range(4)]).T
    opposite = ((v[:, 0] == 0) & (v[:, 3] == 4)) | ((v[:, 0] == 4) & (v[:, 3] == 0))
    np.testing.assert_array_equal((q == n).all(axis=1), opposite)


def legs():
    rng = np.random.default_rng(413)
    _, spin = m.u.frame()
    x, y = (rng.normal(size=(2, 12, 4))+1j*rng.normal(size=(2, 12, 4)))/20
    return x, y, spin


def test_spin_signs_from_independent_pair_amplitudes():
    x, y, spin = legs()
    a = m.u.launch(spin)
    for copy in (False, True):
        _, chance, rho = m.resolve(x, y, spin, copy_ends=copy)
        arms = [np.outer(z, v@a) for v, z in zip(x, y, strict=True)]
        if not copy:
            arms = [sum(arms)]
        assert abs(chance-sum(np.linalg.norm(z)**2 for z in arms)) < 1e-16
        signed = m.distribution(rho, spin)@[1, -1, -1, 1]
        direct = []
        for left in m.axes(m.REFERENCE, m.u.PAULI):
            for right in m.axes(m.TARGET, spin):
                values = [np.vdot(z, right@z@left.T) for z in arms]
                direct.append(sum(values).real/chance)
        np.testing.assert_allclose(signed, direct, atol=1e-14)
        if copy:
            assert abs(signed@[1, 1, 1, -1]) <= 2


def test_move_measure_and_return_leave_the_endpoints_unchanged():
    x, y, spin = legs()
    launched = x@m.u.launch(spin)
    # Add a movable local single, propagate it and return every readout to slot 2.
    for gain in (1., .5):
        e = np.eye(3)
        forward = np.exp(1j*m.t.X*np.pi/2)*m.packet()
        spread = expm(-1j*gain*m.t.H)@forward
        amplitudes = np.einsum("i,kj->ikj", spread, launched)
        recovered = []
        for i in range(3):
            reset = np.outer(e[2], e[i])
            step = np.einsum("ij,jkl->ikl", reset, amplitudes)
            assert not step[:2].any()
            recovered.append(y.T@step[2])
        ideal = y.T@launched
        for factor, pair in zip(spread, recovered, strict=True):
            np.testing.assert_allclose(pair, factor*ideal, atol=1e-15)
        assert abs(sum(np.linalg.norm(z)**2 for z in recovered)-np.linalg.norm(ideal)**2) < 1e-16


def test_all_attempts_are_accounted_for():
    row = m.report(*legs())
    for name in ("unit", "half"):
        block = row[name]["joint"]
        assert sum(block["entered"])+block["missed"]+block["refused"] == m.STARTS
        for n, missed, signs in zip(block["entered"], block["failed"], block["spins"], strict=True):
            assert n == missed+signs["arrivals"]
            assert np.sum(signs["counts"]) == signs["arrivals"]
