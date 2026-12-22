"""Resolve the six symmetric overlap responses in the original passive seam signs."""

import json
from math import log, sqrt

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ...row_22.archive_colour_families import measure as archive
from ...row_22.lean_10m_evidence.collective_readout import recorded_owners
from ...row_29.lean_10m_evidence.shared_polarimeter import (
    booked_words,
    port_frames,
    reciprocal,
    trace_design,
)


def run():
    center, *peers = recorded_owners()
    port_axes, _ = law.port_vectors()
    draw = sim.wide_draws(202)
    sites, features, signs = [], [], []
    for slot, (p, pair) in enumerate(center["gateways"]):
        if np.any(port_axes[pair[0]] + port_axes[pair[1]]):
            continue
        peer, q, back = reciprocal(center, slot, peers)
        assert (center["sector_word"] >> p) & 1 == (peer["sector_word"] >> q) & 1
        x = port_frames(center, p)[:, :, 0]
        w = port_frames(peer, q)[:, :, 0]
        # A native SWAP sign has mean Tr(xx^T ww^T). Split the trace and
        # the five traceless symmetric components in the common booked frame.
        design = np.column_stack((np.ones(len(x)) / 3, trace_design(x) * trace_design(w)))
        overlap = np.einsum("ti,ti->t", x, w) ** 2
        np.testing.assert_allclose(design.sum(axis=1), overlap, atol=1e-12, rtol=0)
        bank = booked_words(center)[:, 30 + slot]
        bits = np.unpackbits(bank[:, None], axis=1, bitorder="little")
        low_owner = min(int(center["owner"]), int(peer["owner"]))
        low_slot = slot if low_owner == int(center["owner"]) else back
        uniforms = np.stack([draw(t, sim.EXTERNAL, low_slot, (low_owner,), 8)[0] for t in range(len(x))])
        np.testing.assert_array_equal(bits, uniforms < ((1 - overlap[:, None]) / 2))
        sites.append([center["reported_row"], p, peer["reported_row"], q])
        features.append(design[500:])
        signs.append(1.0 - 2.0 * bits[500:])

    assert len(sites) == 2
    design = np.vstack(features)
    recorded = np.vstack(signs)
    assert np.linalg.matrix_rank(design) == 6
    estimator = np.linalg.pinv(design)
    coefficients = estimator @ recorded.mean(axis=1)
    # On these two passive seams all nine possible turns are identity. Their
    # sign bits never feed back into either booked frame. Conditional on the
    # other banks each fitted coefficient is a linear sum of independent
    # bounded original signs. Allocate error simultaneously across six sums.
    half_widths = sqrt(2 * log(2 * 6 / 0.01) / recorded.shape[1]) * np.linalg.norm(estimator, axis=1)
    pinned = json.loads(archive.RUN.read_text())["archive"]
    return {
        "source": pinned["prefix"] + "/full.records.npz",
        "etag": pinned["objects"]["full.records.npz"]["etag"],
        "source_and_peer_ports": sites,
        "original_sign_bits_reproduced": 2 * recorded.size,
        "held_sign_bits": recorded.size,
        "basis": ["trace", "x²−y²", "x²+y²−2z²", "xy", "xz", "yz"],
        "held_symmetric_overlap_coefficients": np.round(coefficients, 6).tolist(),
        "simultaneous_99_half_widths": np.round(half_widths, 6).tolist(),
        "expected_coefficients": [1] * 6,
        "held_design_rank": int(np.linalg.matrix_rank(design)),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
