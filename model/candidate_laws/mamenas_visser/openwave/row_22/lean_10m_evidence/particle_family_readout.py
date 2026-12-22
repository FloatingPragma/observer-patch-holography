"""Locate colour-adjoint detector components in original centre-to-peer SWAP records."""

from itertools import combinations
import json
from math import log, sqrt

import numpy as np
from scipy.linalg import block_diag

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_defect_catalogue.particle_search.colour_and_nucleons import pair_modes
from ...row_11.large_slice.collective_port_current import address_response
from ...row_11.large_slice.current_matter_readout import isolated_basis
from ...row_29.lean_10m_evidence.shared_polarimeter import booked_words, port_frames, reciprocal
from .collective_readout import recorded_owners


def classify_analyzers():
    """Use the measured code's commutator representation to tag the detector templates."""
    odd, _, projectors, _ = address_response()
    zeros = np.zeros((3, 3))
    currents = odd + np.array([block_diag(1j * p, zeros) for p in projectors])
    brackets = np.array([a @ b - b @ a for a, b in combinations(currents, 2)])
    generators = isolated_basis(brackets, slice(0, 3)) / sqrt(2)
    names = ["trace", *(f"g{i}" for i in range(1, 9))]
    modes = pair_modes()
    analyzers = np.array([modes[name].reshape(3, 3) for name in names])
    first_bracket = generators[:, None] @ analyzers - analyzers @ generators[:, None]
    casimir = (generators[:, None] @ first_bracket - first_bracket @ generators[:, None]).sum(axis=0)
    np.testing.assert_allclose(casimir[0], zeros, atol=2e-13)
    np.testing.assert_allclose(casimir[1:], 3 * analyzers[1:], atol=2e-13)
    return names, analyzers


def run():
    names, analyzers = classify_analyzers()
    center, *peers = recorded_owners()
    axes, _ = law.port_vectors()
    published = []
    for slot, (p, pair) in enumerate(center["gateways"]):
        if np.any(axes[pair[0]] + axes[pair[1]]):
            continue
        peer, q, _ = reciprocal(center, slot, peers)
        assert (center["sector_word"] >> p) & 1 == (peer["sector_word"] >> q) & 1 == 0
        # Both independent real sharp-stock preparations are transported up
        # to the shared appointment with frames reconstructed from posted turns.
        left, right = [port_frames(owner, port)[500:, :, 0] for owner, port in ((center, p), (peer, q))]
        terms = [np.einsum("ti,kij,tj->tk", v, analyzers, v).real for v in (left, right)]
        design = terms[0] * terms[1]
        overlap = np.einsum("ti,ti->t", left, right)
        np.testing.assert_allclose(design.sum(axis=1), overlap ** 2, atol=2e-13)
        np.testing.assert_allclose(design[:, 0], 1 / 3, atol=2e-13)
        for centre_phase in np.exp(2j * np.pi * np.arange(3) / 3):
            with_phase = np.einsum("ti,ti->t", (centre_phase * left).conj(), right)
            np.testing.assert_allclose(abs(with_phase) ** 2, overlap ** 2, atol=2e-13)
        active = np.any(abs(design) > 1e-12, axis=0)
        assert np.linalg.matrix_rank(design) == active.sum() == 6
        # On this passive seam the draw cannot affect either future setting.
        # Fit the eight original signs per date. Cover all twelve coefficients
        # jointly (six nonzero columns on each of the two pre-enrolled links).
        masks = booked_words(center)[500:, 30 + slot]
        signs = 1.0 - 2.0 * np.unpackbits(masks[:, None], axis=1, bitorder="little")
        extractor = np.linalg.pinv(design[:, active])
        estimates = extractor @ signs.mean(axis=1)
        errors = sqrt(2 * log(2 * 12 / 0.01) / signs.shape[1]) * np.linalg.norm(extractor, axis=1)
        published.append({
            "centre_row_port": [center["reported_row"], p],
            "peer_row_port": [peer["reported_row"], q],
            "held_original_signs": signs.size,
            "singlet_and_adjoint_coefficients": {
                name: {"fit": round(float(value), 6), "simultaneous_99_error": round(float(error), 6)}
                for name, value, error in zip(np.array(names)[active], estimates, errors, strict=True)
            },
            "zero_columns_on_real_reference": np.array(names)[~active].tolist(),
            "distinct_centre_phase_intensity_forecasts": 1,
        })
    assert len(published) == 2
    return published


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
