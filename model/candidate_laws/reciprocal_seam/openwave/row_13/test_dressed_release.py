from fractions import Fraction
import json

import numpy as np
from scipy.sparse.linalg import expm_multiply
from scipy.special import ive

from model.candidate_laws.reciprocal_seam.particles.colour_release import index, indexed_operator
from model.candidate_laws.reciprocal_seam.openwave.row_13.dressed_release import (
    Chamber,
    HERE,
    labelled_routes,
)


def independent_operator(camera):
    """Use the bare release's colexicographic index and its own fermionic sorting convention."""
    h, xyz, _ = indexed_operator([sorted(peers) for peers in camera.adj])
    triples = np.stack(xyz, axis=1)
    matrix = h.tocoo()
    seam = np.full(len(matrix.data), -1, dtype=int)
    current = np.zeros(len(matrix.data), dtype=int)
    for i in np.flatnonzero(matrix.row != matrix.col):
        source, target = triples[matrix.col[i]], triples[matrix.row[i]]
        (a,) = set(source) - set(target)
        (b,) = set(target) - set(source)
        seam[i] = camera.edge_id[a, b]
        current[i] = -1 if a < b else 1
    return matrix, seam, current, triples


def test_source_and_receiver_parities_and_forward_propagator():
    camera = Chamber()
    raw = json.loads((HERE / "dressed-release.json").read_bytes())
    witness = raw["triangular_witness"]
    material, seam, current, triples = independent_operator(camera)
    seen = raw["triangular_receiver"]["two_seam_readout"]
    controls = [camera.edge_id[tuple(edge)] for edge in seen["seams_low_bit_first"]]
    source = index(*camera.face)
    target = index(*seen["sites"])
    mod = 1000000007
    bare = material.data.copy()
    for mask, expected in enumerate(seen["character_coefficients"]):
        material.data = (2 * bare).astype(np.int64)
        for i, link in enumerate(controls):
            if mask & (1 << i):
                material.data[seam == link] *= -1
        h = material.tocsr()
        v = np.zeros(h.shape[0], dtype=np.int64)
        v[source] = 1
        for k in range(1, 13):
            v = (h @ v) % mod
            assert v[target] == (expected % mod if k == 12 else 0)
    assert seen["character_coefficients"] == [0, 0, 0, -48224]
    word = witness["signed_word"]
    assert labelled_routes(camera.face, tuple(witness["sites"]), word) == (570, 1494)
    assert Fraction(witness["finite_exposure"]["joint_probability_lower_bound"]) > Fraction(1516, 10**116)

    # Independently evaluate both times on the first complex character using
    # sparse matrix exponentiation, with no Chebyshev recurrence or compact addressing.
    pilot = raw["sharp_field_pilot"]
    angles = np.random.default_rng(pilot["seed"]).uniform(-np.pi, np.pi, len(camera.edges))
    material.data = bare * np.exp(-1j * current * angles[seam])
    h = material.tocsr()
    assert np.max(abs((h - h.getH()).data), initial=0) < 1e-13
    h.setdiag(h.diagonal() - 114)
    v = np.zeros(h.shape[0], dtype=complex)
    v[source] = 1
    complete = np.all((triples >= 12) & (triples < 24), axis=1)
    triangle = complete & np.array([camera.is_face(s) for s in triples])
    panels = []
    for t in (4, 16):
        wave = expm_multiply((-1j * t) * h, v, traceA=-1j * t * h.diagonal().sum())
        assert abs(np.linalg.norm(wave) - 1) < 1e-11
        panels.append([sum(abs(wave[complete]) ** 2), sum(abs(wave[triangle]) ** 2)])
    np.testing.assert_allclose(
        np.transpose(panels), pilot["first_character_complete_then_triangular"], rtol=6e-7, atol=0
    )

    # Independent Gaussian calculation: expand exp[-(H-centre)^2] on
    # the squared operator using positive modified-Bessel coefficients.
    # Evolve that filtered state separately on a replicated held character.
    filt = pilot["filtered_below_breakup"]
    angles = np.random.default_rng(filt["held_character_seed"]).uniform(-np.pi, np.pi, len(camera.edges))
    material.data = bare * np.exp(-1j * current * angles[seam])
    h = material.tocsr()
    h.setdiag(h.diagonal() - filt["gaussian_centre"])
    span = 57.5
    gamma = span**2 / 2
    c = ive(np.arange(721), gamma)
    c[1:] *= 2
    eta = np.arcsinh(721 / gamma)
    assert 2 * np.exp(gamma * (np.cosh(eta) - 1) - 721 * eta) / (1 - np.exp(-eta)) < 1e-60

    def square_step(x):
        return x - (h @ (h @ x)) / gamma

    previous, present = v, square_step(v)
    filtered_wave = c[0] * previous + c[1] * present
    for ck in c[2:]:
        previous, present = present, 2 * square_step(present) - previous
        filtered_wave += ck * present
    evolved = expm_multiply(-16j * h, filtered_wave, traceA=-16j * h.diagonal().sum())
    observed = [
        [sum(abs(x[region]) ** 2) for x in (filtered_wave, evolved)] for region in (complete, triangle)
    ]
    np.testing.assert_allclose(
        observed, filt["first_character_complete_then_triangular_t0_t16"], rtol=5e-3, atol=0
    )
