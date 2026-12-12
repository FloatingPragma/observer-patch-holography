"""Audit exposure order by exact phase propagation and direct click sums."""

from fractions import Fraction as F

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    frame_escape as src, frame_split as split,
)


def laplacian(group):
    lap = np.zeros((10, 10), dtype=int)
    for k in group:
        i, j = src.EDGES[k]
        lap[i, j] = lap[j, i] = -1
        lap[i, i] += 1
        lap[j, j] += 1
    return lap


def test_exact_two_step_line():
    for gain, groups in split.ORDERS.values():
        assert sorted(sum(groups, ())) == list(range(9))
    gain, groups = split.ORDERS["stars"]
    # Integers in units of -1/108 radian on the signed even amplitudes.
    phase = np.zeros(10, dtype=int)
    phase[8] = 18
    start = phase.copy()
    for edges, sites in zip(groups, ([0, 2, 4, 6], [2, 4, 6, 8]), strict=True):
        assert len(set(phase[sites])) == 1
        active = np.zeros_like(phase)
        active[sites] = src.R[sites]
        lap = laplacian(edges)
        np.testing.assert_array_equal(lap @ active, active)
        np.testing.assert_array_equal(lap @ (src.R-active), 0)
        phase[sites] += 18*gain
        phase += src.field(0)
    np.testing.assert_array_equal((phase-start)[::2], [18]*5)
    assert split.bounds("stars", bright=True)[13][2] < F(2, 10**20)


def test_late_counter_bounds():
    all_edges = split.bounds("all")
    for k, expected in ((13, "0.200368790188121"), (42, "0.105713102233996"),
                        (43, "0.055773456335855")):
        lo, hi, _ = all_edges[k]
        assert F(expected)-F(1, 10**15) < lo <= hi < F(expected)+F(1, 10**15)
    assert all_edges[43][2] < F(747, 1000)
    assert all_edges[49][2] < F(24, 10**19)
    assert split.bounds("matching")[25][2] < F(11, 10**24)
    assert split.bounds("fast_matching")[13][2] < F(13, 10**19)
    for setting in ("simultaneous", "stars"):
        lo, hi, _ = split.bounds(setting)[13]
        assert F(1, 5) <= lo <= hi < F(1, 5)+F(1, 10**34)


def test_counter_and_probe():
    table = split.run()
    field = np.diag(np.exp(-1j*np.array(src.field(0))/108))
    for setting in ("simultaneous", *split.ORDERS):
        if setting == "simultaneous":
            sequence = [expm(-1j*src.hamiltonian()/3)]
        else:
            gain, groups = split.ORDERS[setting]
            sequence = [field @ expm(-1j*gain*laplacian(group)/6) for group in groups]
        period = np.eye(10)
        for u in sequence*(6//len(sequence)):
            period = u @ period
        state = np.eye(10)[:, 0]
        loss = 0.
        for _ in range(src.CHECKS):
            state = period @ state
            loss += abs(state[9])**2
            state[9] = 0
        row = table[setting]
        assert abs(1-loss-row["survival"][src.CHECKS]) < 2e-11
        delayed = sequence[0] @ state
        hand = np.exp(1j/12)*np.array([state[0], delayed[0], ((sequence*2)[1] @ delayed)[0]])
        expected = np.array(row["quadratures"]) @ [1, 1j]
        np.testing.assert_allclose(hand, expected, rtol=0, atol=2e-11)
        # Reconstruct the two current ports without using the splitter matrix.
        a, b = field[1, 1]*delayed[0], field[2, 2]*delayed[2]
        total, score = abs(a)**2+abs(b)**2, 2*(a.conjugate()*b).imag
        np.testing.assert_allclose(row["probabilities"],
                                   [(total-score)/2, (total+score)/2, 1-loss-total, loss],
                                   rtol=0, atol=2e-11)
        assert sum(row["counts"]) == split.TRIALS
        assert abs(row["contrast"]-score) < table["radius"]
    z = np.array(table["stars"]["quadratures"]) @ [1, 1j]
    np.testing.assert_allclose(z/z[0], np.exp(-1j*np.array([0, .25, 1/6])), atol=1e-14)
    readings = [table[k]["contrast"] for k in ("stars", "all", "simultaneous")]
    assert min(np.diff(readings)) > 2*table["radius"]
