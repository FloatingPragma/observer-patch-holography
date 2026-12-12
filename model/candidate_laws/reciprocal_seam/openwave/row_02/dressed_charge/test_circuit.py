"""Cross-check the ring on a Cartesian oscillator grid with a single phase cut."""

from dataclasses import replace
from math import pi

import numpy as np
import pytest
from scipy import sparse
from scipy.linalg import expm
from scipy.sparse.linalg import eigsh

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import circuit


def cartesian(ring, q, extent=5):
    """Truncate the oscillator generators first, never using a Laguerre matrix."""
    a = np.diag(np.sqrt(np.arange(1, extent)), 1)
    count = np.arange(extent)
    energy = sum(w*n for w, n in zip(ring.frequencies, np.meshgrid(
        count, count, count, indexing="ij"), strict=True)).ravel()
    h = sparse.diags((energy+ring.potential[:, None]+ring.gain).ravel(), dtype=complex)
    # Accumulate the entire twist on the closing link. There is no additional
    # jump from the endpoint-frame convention on the other five links.
    for i, z in enumerate(ring.jumps):
        d = sparse.csr_matrix([[1.]])
        for shift in z:
            d = sparse.kron(d, expm(shift*(a.T-a)), format="csr")
        entry = -ring.gain/2*np.exp(6j*q*(i == 5))
        route = sparse.coo_matrix(([entry], ([(i+1) % 6], [i])), shape=(6, 6))
        leg = sparse.kron(route, d, format="csr")
        h = h+leg+leg.conj().T
    return eigsh(h, k=1, v0=np.ones(h.shape[0]), which="SA", tol=1e-12,
                 return_eigenvectors=False)[0]


@pytest.mark.parametrize("gain,inv", [(1., 1.19711), (.5, 3.51646)])
def test_two_panels_and_detector(gain, inv):
    ring = circuit.circuit(gain)
    reports, filters, samples, slopes = circuit.compare(ring)
    assert max(x["contamination"] for x in filters) < 1.e-9
    assert min(x["success_lower"] for x in filters) > .024
    lo, hi = reports[0]["inverse"]
    assert lo < inv < hi and hi-lo < 3e-5
    assert reports[0]["impulse"][0] > reports[0]["equilibrium"][1]
    assert slopes[0][1] < slopes[1][0]
    for (a, b), (u, v) in zip(samples, circuit.gains([r["energy"] for r in reports])):
        assert a < u < v < b
    # A second calculation obtains both the stationary current and curvature
    # from energy differences without invoking the linear response solve.
    step = .001
    e0 = cartesian(ring, 0)
    response = 2*(cartesian(ring, step)-e0)/step**2
    assert abs(response-1/inv) < 1e-5
    e = cartesian(ring, .2)
    assert abs(e-reports[2]["energy"][0]) < 1e-8
    slope = (cartesian(ring, .2+step)-cartesian(ring, .2-step))/(2*step)
    assert abs(slope-np.mean(reports[2]["current"])) < 2e-6


def test_separate_static_and_radiative_response():
    ring = circuit.circuit()
    control = replace(ring, jumps=0*ring.jumps)
    flat = replace(ring, potential=0*ring.potential)
    free = replace(control, potential=0*ring.potential)
    lifted = replace(ring, frequencies=ring.frequencies + 2*pi/circuit.path.H)
    for r, expected in ((control, .86249), (flat, .97445), (free, 1.)):
        low = circuit.spectra(r, biases=(0,), cutoff=5)[0]
        np.testing.assert_allclose(low["equilibrium"], expected, atol=3e-5)
    np.testing.assert_allclose(np.exp(1j*lifted.frequencies*circuit.path.H),
                               np.exp(1j*ring.frequencies*circuit.path.H), atol=1e-14)
    other = circuit.spectra(lifted, biases=(0,), cutoff=5)[0]
    assert other["equilibrium"][0] > .8355
    # An unwrapped zero-flux relabelling cannot affect the ground energy.
    np.testing.assert_allclose(cartesian(ring, .13), cartesian(ring, .13+pi/3), atol=1e-11)


def test_lifts_and_synthetic_relativistic_shell():
    with pytest.raises(ValueError, match="phase cut"):
        circuit.read_energy([[0, 2048]], 4096, 0, 100)
    with pytest.raises(ValueError, match="turn count"):
        circuit.read_energy([[4096, 2048], [2048, 4096]], 4096, 0, 100)
    with pytest.raises(ValueError, match="clean phase"):
        circuit.read_energy([[2048, 2048]], 4096, 0, 100)
    k = [np.hypot(.7, 2*q)-.7 for q in circuit.BIASES[1:]]
    slopes = circuit.secants([(x, x) for x in k])
    np.testing.assert_allclose(slopes, .25, atol=1e-12)


def test_no_projection_between_hops():
    r = circuit.circuit()
    _, u, twice = circuit.compress(r, 2)
    state = np.eye(u.shape[0])[:, 0]
    assert np.linalg.norm(twice@state-u@(u@state)) > 1e-5
    # Forward and reverse jumps back to one address agree on this endpoint.
    assert circuit.tail(state, 0*state, u, twice) > 0
    assert circuit.tail(0*state, state, u, twice) > 0


def test_pairwise_consistent_doublings_can_exclude_a_common_rate():
    n = 2**22
    delta = np.arcsin(2*np.sqrt(np.log(2*100/.01)/n))
    phases = [.1]
    # Each adjacent pair overlaps (2.6 < 3), but the first and last
    # disagree by 7.8 radii, above the fourfold allowance of 5.
    for _ in range(2):
        phases.append(2*phases[-1]+2.6*delta)
    samples = np.rint((1+np.column_stack([np.cos(phases), np.sin(phases)]))*n/2).astype(int)
    with pytest.raises(ValueError, match="turn count"):
        circuit.read_energy(samples, n, 0, 100)
    with pytest.raises(ValueError, match="valid pair"):
        circuit.read_energy(np.empty((0, 2), int), n, 0, 100)
