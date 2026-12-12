"""Cross-check terminal insertion, work, spectral enclosures and the detector."""

from fractions import Fraction as F

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    charge_travel as travel, terminals,
)
from model.candidate_laws.reciprocal_seam.electric import swap_term


def test_endpoint_transposition_moves_the_full_current():
    arm, _, edges, _, _ = terminals.arrangement(8)
    initial = terminals.prepare(8)
    for blank in (0, 4):
        for j in range(len(arm)):
            # Use a sharp neutral word with the selected site available.
            word = initial[-j:] + initial[:-j]
            assert word[j] == 0
            stocks = {a: (5 if bit else blank) for a, bit in zip(arm, word, strict=True)}
            stocks[11] = 5
            old = stocks.copy()
            path = (11, *arm[:j+1])
            outward = list(zip(path[:-1], path[1:], strict=True))
            current = dict.fromkeys(outward, 0)
            for a, b in outward + outward[-2::-1]:
                assert (a, b) in edges or (b, a) in edges
                term = swap_term(stocks[a], stocks[b], current[a, b])
                current[a, b] = term.flux
                stocks[a], stocks[b] = term.left, term.right
            assert stocks == {**old, 11: blank, arm[j]: 5}
            assert set(current.values()) == {3}


def test_line_weights_and_dense_time_evolution():
    m = 8
    zero, added = [terminals.sector(m, ends, 1) for ends in ((1, 0), (0, 0))]
    weights, changes = travel.comparison(m, 1)
    columns = []
    for j, (p, z) in enumerate(weights):
        insert = (added.arm.words == 1)[:, j]
        images = np.zeros(len(insert))
        images[insert] = zero.ground[zero.arm.words[:, j] == 0]
        np.testing.assert_allclose(images @ images, float(p), atol=1e-10)
        state = images/np.linalg.norm(images)
        np.testing.assert_allclose((added.ground @ state)**2, float(z), atol=1e-10)
        columns.append(added.modes.T @ state)
    stay, far = travel.detector_bounds(weights[0], weights[-1])
    phases = np.exp(-1j*np.outer([0, 1, 54, 300, 2048], added.energies)/3)
    reads = abs((phases*columns[0]) @ np.array(columns).T)**2
    assert min(reads[:, 0])*float(weights[0][0]) >= float(stay)
    assert max(reads[:, -1])*float(weights[-1][0]) <= float(far)
    assert 0 < reads[0, -1] < reads[0, 0]

    def work(line, load_only):
        occupancy = np.ones_like(line.arm.words) if load_only else line.arm.words
        kicked = line.ground*np.exp(1j*occupancy @ np.arange(1, m+1)*np.pi)
        return np.vdot(kicked, line.arm.matrix @ kicked).real - line.energy

    np.testing.assert_allclose(work(added, False)-work(zero, False), 2*float(sum(changes)))
    np.testing.assert_allclose(work(added, True), 0, atol=1e-12)
    forecast = list(travel.trial_panel())
    for field, site, score, counts in forecast:
        assert sum(counts) == 32768
        assert abs((counts[2]-counts[0])/sum(counts) - score) < .022
        if field:
            np.testing.assert_allclose(score, float(weights[site-1][0])*reads[2, site-1])
        elif site == 8:
            assert score > .23 > float(far)


def test_launch_and_conditioned_blank_have_the_same_immediate_response():
    g = travel.sector(8, 0, 1)
    h = travel.sector(8, 1, 1)
    blank = {w: a if not w & 1 else 0 for w, a in g.items()}
    inserted = {w: blank.get(w ^ 1, 0) for w in h}
    assert travel.response(blank, 1, 8) == travel.response(inserted, 1, 8)


@pytest.mark.parametrize("gain", (1, .5))
def test_full_receiver_bounds_and_controls(gain):
    for m in (8, 12, 16):
        weights, changes = travel.comparison(m, gain)
        stay, far = travel.detector_bounds(weights[0], weights[-1])
        assert stay > F(416, 1000) and far < F(70, 1000)
        if m == 16:
            assert far < F(343, 10_000)
        error = 2*F(gain)*travel.EPS
        assert changes[0] + error < 0 < changes[2] - error
        assert sum(changes) + (m-1)*error < F(-22, 100)
        control, off = travel.comparison(m, gain, False)
        assert set(control) == {(F(1, 2), F(m//2+1, m))}
        assert sum(off) == -F(gain)/m
    assert F(-4, 10000) < travel.load_control(gain) < 0


def test_extent_of_checks():
    # A two-word chain has a dark constant mode and an excitation at 20.
    rate = 10*travel.arm.UNIT
    adjacency = [[1], [0]]
    assert travel.high_tail([rate]*2, rate, adjacency, 0) >= F(1, 2)
    with pytest.raises(ValueError, match="resolution"):
        travel.certificate([1, 2], [rate]*2, rate, adjacency)
    with pytest.raises(ValueError, match="unresolved"):
        travel.detector_bounds((F(1, 2), F(1, 3)), (F(1, 2), F(1, 4)))
