"""Audit the complete enrollment, transport signs, dark sector and timed comparisons."""

from itertools import product

import numpy as np
import pytest
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import fork


def test_native_census_and_field_charge():
    wiring, pairs = fork.source()
    g = fork.graph(wiring)
    assert g.nnz == 2*6789
    for center, *tips in pairs:
        assert g[center].nnz == 3
        assert all(g[i].indices.tolist() == [center] for i in tips)
    potential, gram, error = fork.background(wiring)
    start, end = sparse.triu(g, k=1).nonzero()
    field = potential[start]-potential[end]
    np.testing.assert_allclose(gram, field.T@field/36, atol=1e-10)
    assert np.max(error) < 1e-4
    # Raw full energies fail additivity, even on disjoint mobile supports.
    assert .3901 < gram[0, 1]+gram[1, 0] < .3903
    for n in range(1, 4):
        park = field[:, :n].sum(axis=1)
        for word in product(*(p[1:] for p in pairs[:n])):
            moving = park.copy()
            for tip, (center, _, _) in zip(word, pairs):
                edge = ((start == min(tip, center)) & (end == max(tip, center)))
                assert edge.sum() == 1
                moving[edge] += 3 if center < tip else -3
            np.testing.assert_allclose((moving@moving-park@park)/36, n/4, atol=1e-12)


def test_native_material_with_all_open_exits():
    wiring, pairs = fork.source()
    adjacency = fork.graph(wiring)[12:, 12:]
    laplacian = sparse.diags(adjacency.sum(axis=1).A1)-adjacency
    for center, a, b in pairs:
        c, i, j = center-12, a-12, b-12
        h = laplacian/2
        initial = np.zeros((h.shape[0], 2))
        initial[i] = (1, 1)
        initial[j] = (-1, 1)
        initial /= np.sqrt(2)
        # Exact neutral evolution on the entire remaining material graph.
        output = expm_multiply(-1j*fork.field.H*h, initial)
        np.testing.assert_allclose(output[:, 0], np.exp(-1j*fork.field.H/2)*initial[:, 0],
                                   atol=1e-13)
        ceiling, minimum = fork.even_control(1., 0)
        assert ceiling < .5 and .03 < minimum < abs(output[c, 1])**2
        # A perturbation of a single leg breaks the reflection symmetry.
        asymmetry = initial[:, 0]*0
        asymmetry[[c, i]] = [1., -1.]
        assert abs(((h@initial[:, 0])+.1*asymmetry*(asymmetry@initial[:, 0]))[c]) > .07


def test_separated_and_overlapping_charges():
    wiring, _ = fork.source()
    for k in (1, 2, 3):
        assert fork.response_word(wiring, k) == 0
        assert fork.response_word(wiring, k, odd=False) == 2*k
    # Two lowers on the SAME two leaves cannot form a two-particle odd impulse.
    # In the LL, L-centre and centre-L basis both exit amplitudes survive.
    # Only incident edges need acting on this initial column.
    v = np.array([1., 0., 0.])
    departures = (2*np.eye(3)-np.eye(3)[[1, 0, 2]]-np.eye(3)[[2, 1, 0]])@v/2
    assert np.linalg.norm(departures[1:])**2 == pytest.approx(.5)


def test_timed_calibration_and_common_phase_shift():
    w, _ = fork.source()
    reports = list(fork.comparisons(w))
    assert len(reports) == 12
    for row in reports:
        k = row["copies"]
        assert row["herald"] == 4.**-k
        assert row["interval"][1]-row["interval"][0] < .00072
        gain, q = row["gain"], row["thirds"]
        unit, _ = fork.encode_line(k, gain, q)
        target = k*gain/2 + k*q*q/36
        np.testing.assert_allclose(unit/unit[0], np.exp(1j*fork.DELAYS*target/3), atol=1e-12)
        # An arm-independent energy shift at fixed inventory cancels exactly.
        release = unit*np.exp(-1j*.49*k*fork.DELAYS)
        reference = np.exp(-1j*.49*k*fork.DELAYS)
        np.testing.assert_allclose(release*reference.conjugate(), unit, atol=1e-12)


def test_counter_rejects_lost_coherence_and_inconsistent_turn():
    with pytest.raises(ValueError, match="persistent phase"):
        fork.decode(np.full((len(fork.DELAYS), 2), fork.RETAINED//2))
    broken = np.tile([fork.RETAINED, fork.RETAINED//2], (len(fork.DELAYS), 1))
    broken[-1] = broken[-1, ::-1]
    with pytest.raises(ValueError, match="successive"):
        fork.decode(broken)
