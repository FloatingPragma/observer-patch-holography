"""Test transverse polarization against the center's original shared gateway comparisons."""

from hashlib import sha256
import gzip
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation import dynamic_slice as simulator
from ....row_22.archive_colour_families import measure as archive
from ....row_29.emitted_plane.measure import chord_in_receiver_frame
from ....row_29.lean_10m_evidence import shared_polarimeter as polarimeter


HERE = Path(__file__).resolve().parent
WINDOWS = ((0, 500), (500, 1000), (0, 1000))
COMPARISONS = 4 * len(WINDOWS)
ROUNDING_MARGIN = 1e-8


def rotation_bound(frames):
    """Bound the averaged longitudinal response for any fixed axis and launch density."""
    basis = polarimeter.symmetric_basis()
    rotated = frames[:, None] @ basis[None, :] @ frames[:, None].transpose(0, 1, 3, 2)
    transfer = np.einsum("aij,bij->ab", basis, rotated.mean(axis=0))
    orthogonality = np.max(abs(frames.transpose(0, 2, 1) @ frames - np.eye(3)))
    assert orthogonality < ROUNDING_MARGIN / 100
    singular_max = np.linalg.svd(transfer, compute_uv=False)[0]
    # A pure axial effect and any normalized real part of a density each have
    # traceless Frobenius norm at most sqrt(2/3). Contraction then bounds their pairing.
    lower = 1 / 3 - 2 * singular_max / 3 - ROUNDING_MARGIN
    assert lower > 0
    return {
        "largest_traceless_transfer_singular_value": round(float(singular_max), 10),
        "maximum_frame_orthogonality_residual": float(orthogonality),
        "longitudinal_mean_lower_any_fixed_axis_and_launch": round(float(lower), 9),
    }


def direction(source, source_port, receiver, receiver_port, words):
    frames = polarimeter.port_frames(source, source_port)
    reference = polarimeter.port_frames(receiver, receiver_port)[:, :, 0]
    axis = chord_in_receiver_frame(int(source["owner"]), int(receiver["owner"]))[:3]
    np.testing.assert_allclose(axis @ axis, 1, atol=1e-13)
    # Maximum squared overlap of any normalized transverse polarization with the
    # actual receiver reference. A reference projected into the plane attains it.
    transverse = reference - (reference @ axis)[:, None] * axis
    ceiling = np.einsum("ti,ti->t", transverse, transverse)
    np.testing.assert_allclose(ceiling, 1 - (reference @ axis) ** 2, atol=1e-11)
    selected = ceiling <= 0.25
    counts = np.fromiter((int(b).bit_count() for b in words), dtype=int)
    panels = []
    for start, stop in WINDOWS:
        enrolled = selected[start:stop]
        dates = int(enrolled.sum())
        assert dates > 0
        negatives = int(counts[start:stop][enrolled].sum())
        shots = 8 * dates
        signed = 1 - 2 * negatives / shots
        upper = float(ceiling[start:stop][enrolled].mean())
        margin = sqrt(2 * log(COMPARISONS / 0.01) / shots)
        signed_lower = signed - margin
        # For arbitrary mixed or complex input at each date:
        # s_t <= (sqrt(c_t) + sqrt(L_t))^2. Apply Cauchy-Schwarz across dates.
        weight = max(0, sqrt(max(0, signed_lower)) - sqrt(upper + ROUNDING_MARGIN)) ** 2
        panels.append({
            "sweeps": [start + 1, stop],
            "aligned_dates": dates, "shared_shots": shots, "minus_signs": negatives,
            "signed_overlap_mean": round(signed, 9),
            "any_transverse_overlap_upper": round(upper + ROUNDING_MARGIN, 9),
            "simultaneous_one_sided_99_margin": round(margin, 9),
            "excess_over_transverse_ceiling_99_lower": round(signed_lower - upper - ROUNDING_MARGIN, 9),
            "aligned_longitudinal_weight_99_lower": round(weight, 9),
            "booked_rotation_bound": rotation_bound(frames[start:stop]),
        })
    return {
        "source_row": source["reported_row"], "source_port": source_port,
        "receiver_row": receiver["reported_row"], "receiver_port": receiver_port,
        "geometric_chord_in_receiver_chart": axis.tolist(), "panels": panels,
    }


def run():
    data = json.loads(gzip.decompress(archive.RECEIPT.read_bytes()))
    metadata = json.loads(archive.RUN.read_bytes())
    archive.verify_excerpt(data["excerpts"], metadata["archive"], data["source"])
    center, *peers = data["excerpts"]
    directions, controls = [], []
    draw = simulator.wide_draws(202)
    for slot, (port, _) in enumerate(center["gateways"]):
        peer, q, back = polarimeter.reciprocal(center, slot, peers)
        words = polarimeter.booked_words(center)[:, 30 + slot]
        np.testing.assert_array_equal(words, polarimeter.booked_words(peer)[:, 30 + back])
        lo = min(int(center["owner"]), int(peer["owner"]))
        draw_slot = slot if lo == int(center["owner"]) else back
        uniforms = np.stack([draw(t, simulator.EXTERNAL, draw_slot, (lo,), 8)[0] for t in range(1000)])
        if ((center["sector_word"] >> port) ^ (peer["sector_word"] >> q)) & 1:
            p_minus = np.full(1000, 0.5)
            controls.append({
                "center_port": port, "receiver_row": peer["reported_row"], "receiver_port": q,
                "shared_shots": 8000, "observed_minus_signs": sum(int(b).bit_count() for b in words),
                "exact_p_minus_for_all_orientations": 0.5,
            })
        else:
            source = polarimeter.port_frames(center, port)[:, :, 0]
            remote = polarimeter.port_frames(peer, q)[:, :, 0]
            p_minus = (1 - np.einsum("ti,ti->t", source, remote) ** 2) / 2
            directions.extend([direction(center, port, peer, q, words),
                               direction(peer, q, center, port, words)])
        np.testing.assert_array_equal(np.packbits(uniforms < p_minus[:, None],
                                                  axis=1, bitorder="little").ravel(), words)
    assert len(directions) == 4 and len(controls) == 1
    return {
        "archive_receipt_sha256": sha256(archive.RECEIPT.read_bytes()).hexdigest(),
        "run_receipt_sha256": sha256(archive.RUN.read_bytes()).hexdigest(),
        "center_row": center["reported_row"], "distinct_original_shared_bits_replayed": 24000,
        "familywise_probability": 0.99, "retrospective_one_sided_comparisons": COMPARISONS,
        "analyzer_selection": "within 30 degrees of either signed geometric chord",
        "opposite_sector_control": controls[0], "directional_tests": directions,
    }


if __name__ == "__main__":
    result = run()
    # Preserve exact counts and hashes while allowing last-bit BLAS variation.
    def rounded(raw):
        return round(float(raw), 8)

    expected = json.loads((HERE / "photon-transverse-signs.json").read_text(), parse_float=rounded)
    reproduced = json.loads(json.dumps(result, allow_nan=False), parse_float=rounded)
    if reproduced != expected:
        raise SystemExit("Transverse-sign replay differs from the saved receipt.")
    for link in result["directional_tests"]:
        panel = link["panels"][-1]
        print(f'{link["source_row"]}:{link["source_port"]} -> '
              f'{link["receiver_row"]}:{link["receiver_port"]}  '
              f'observed {panel["signed_overlap_mean"]:.3f}, transverse ceiling '
              f'{panel["any_transverse_overlap_upper"]:.3f}, '
              f'99% excess >= {panel["excess_over_transverse_ceiling_99_lower"]:.3f}')
