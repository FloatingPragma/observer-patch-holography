"""Compare candidate Maxwell dressings of the X donor against its ordinary tape."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import pi
from pathlib import Path
import re

import numpy as np

from model.executable_model.carrier import cell

from .....row_20.comparison_green.instrument import lean_labels
from ..electron_spin_charge import charge_readout
from ..spectator_work_meter import enrolled, lab


RECEIPT = Path(__file__).with_name("receipt.json")
SWEEPS = 1000
STEP = 1 / 4
TRIANGLE = (1, 8, 9)
ARMS = ("ordinary", "plus_cycle", "minus_cycle")


def geometry(port_map):
    seams = tuple(lab.law.LABELLING)
    faces = [
        v
        for v in combinations(range(12), 3)
        if all(edge in seams for edge in combinations(v, 2))
    ]
    lean_path = (
        Path(__file__).resolve().parents[8] / "Lean/Screen/LocalFaceMaxwellAction.lean"
    )
    table = (
        lean_path.read_text()
        .split("def faceVertices", 1)[1]
        .split("![", 1)[1]
        .split("]", 1)[0]
    )
    lean_faces = {
        tuple(sorted(map(int, v)))
        for v in re.findall(r"\((\d+), (\d+), (\d+)\)", table)
    }
    assert len(faces) == len(lean_faces) == 20
    assert {tuple(sorted(port_map[p] for p in face)) for face in faces} == lean_faces
    boundary = np.zeros((12, 30), dtype=int)
    curl = np.zeros((20, 30), dtype=int)
    for edge, (a, b) in enumerate(seams):
        boundary[a, edge], boundary[b, edge] = -1, 1
    for face, (a, b, c) in enumerate(faces):
        curl[face, [seams.index(e) for e in ((a, b), (b, c), (a, c))]] = [1, 1, -1]
    np.testing.assert_array_equal(boundary @ curl.T, 0)
    assert np.linalg.matrix_rank(boundary) == 11
    assert np.linalg.matrix_rank(curl) == 19
    return boundary, curl, curl[faces.index(TRIANGLE)]


def fields(charge, boundary, curl, cycle):
    """Coulomb initial data and an optional divergence-free first impulse."""
    load = charge * (np.eye(12)[lab.PORTS[0]] - 1 / 12)
    longitudinal = boundary.T @ np.linalg.solve(
        boundary @ boundary.T + np.ones((12, 12)) / 12, load
    )
    magnetic = curl.T @ curl
    # Choose the first nonzero face phase independently of the observer counts.
    impulse = charge * (pi / (9 * STEP**2)) * cycle
    potentials = np.zeros((3, SWEEPS + 2, 30))
    potentials[:, 1] = -STEP * longitudinal
    currents = np.zeros((3, SWEEPS, 30))
    currents[1, 0], currents[2, 0] = impulse, -impulse
    for date in range(SWEEPS):
        a, b = potentials[:, date], potentials[:, date + 1]
        potentials[:, date + 2] = (
            2 * b - a + STEP**2 * (currents[:, date] - b @ magnetic)
        )
    electric = -np.diff(potentials, axis=1) / STEP
    gauss_error = float(np.max(np.abs(electric @ boundary.T - load)))
    ampere_error = float(
        np.max(
            np.abs(
                np.diff(electric, axis=1)
                - STEP * (potentials[:, 1:-1] @ magnetic - currents)
            )
        )
    )
    assert gauss_error < 5e-10 and ampere_error < 5e-10
    np.testing.assert_allclose(currents @ boundary.T, 0, atol=1e-14, rtol=0)
    np.testing.assert_allclose(potentials[0] @ curl.T, 0, atol=3e-10, rtol=0)
    return potentials, {
        "step_in_model_units": STEP,
        "declared_compensated_source_load": np.round(load, 12).tolist(),
        "first_current_impulses_oriented_face_amplitude": [
            round(float(j @ cycle / (cycle @ cycle)), 12) for j in currents[:, 0]
        ],
        "maximum_Gauss_and_Ampere_residual_bound": 5e-10,
    }


def archived_tape(owners, words, capture, potentials):
    """Rebook conditional histories with exactly the independent archive draws."""
    marks = (words[:, None] >> np.arange(12)) & 1
    stocks = np.zeros((3, 2, 12, 3), complex)
    stocks[..., 0] = 1
    pairs = (*lab.law.LABELLING, lab.PORTS)
    rotations = np.array(
        [[lab.sim.rotation(*pair, n) for n in range(9)] for pair in pairs]
    )
    for left, right in ((slice(0, 3), slice(3, 6)), (slice(3, 6), slice(0, 3))):
        np.testing.assert_allclose(rotations[..., left, right], 0, rtol=0, atol=1e-14)
    rotations = np.stack((rotations[..., :3, :3], rotations[..., 3:, 3:]), axis=1)
    phases = potentials - potentials[0]
    transcripts = [sha256() for _ in ARMS]
    margin, max_prob_error, max_click_error = 1.0, 0.0, 0.0
    for sweep in range(SWEEPS):
        banks = np.zeros((3, 2, 31), dtype=np.uint8)
        for seam in range(30) if sweep % 2 == 0 else range(29, -1, -1):
            p, q = pairs[seam]
            overlap = np.einsum("aoi,aoi->ao", stocks[:, :, p].conj(), stocks[:, :, q])
            p_minus = np.clip(
                (1 - (marks[:, p] == marks[:, q]) * abs(overlap) ** 2) / 2, 0, 1
            )
            draws = lab.DRAW(sweep, lab.sim.INTERNAL, seam, owners, 8)
            margin = min(margin, float(np.min(abs(draws - p_minus[0, :, None]))))
            max_prob_error = max(
                max_prob_error, float(np.max(abs(p_minus - p_minus[0])))
            )
            signs = draws < p_minus[..., None]
            counts = signs.sum(axis=-1)
            banks[:, :, seam] = np.packbits(signs, axis=-1, bitorder="little")[..., 0]
            for port, orientation in ((p, 1), (q, -1)):
                turn = rotations[seam, marks[:, port], counts]
                next_stocks = np.einsum("aoij,aoj->aoi", turn, stocks[:, :, port])
                # Both hypotheses use the same turn and differ by one-port scalar phases.
                next_stocks[:, 0] *= np.exp(
                    1j * orientation * marks[0, port] * phases[:, sweep + 1, seam, None]
                )
                stocks[:, :, port] = next_stocks
        p, q = lab.PORTS
        assert marks[0, p] == marks[1, q] == 1
        overlap = np.einsum("ai,ai->a", stocks[:, 0, p].conj(), stocks[:, 1, q])
        p_minus = np.clip((1 - abs(overlap) ** 2) / 2, 0, 1)
        draws = lab.DRAW(sweep, lab.sim.EXTERNAL, 1, (owners[0],), 8)[0]
        margin = min(margin, float(np.min(abs(draws - p_minus[0]))))
        max_prob_error = max(max_prob_error, float(np.max(abs(p_minus - p_minus[0]))))
        signs = draws < p_minus[:, None]
        banks[:, :, 30] = np.packbits(signs, axis=-1, bitorder="little")
        for owner, port in enumerate((p, q)):
            turn = rotations[30, 1, signs.sum(axis=-1)]
            stocks[:, owner, port] = np.einsum(
                "aij,aj->ai", turn, stocks[:, owner, port]
            )

        probabilities = np.clip(1 - abs(stocks[..., 0]) ** 2, 0, 1)
        max_click_error = max(
            max_click_error, float(np.max(abs(probabilities - probabilities[0])))
        )
        uniforms = lab.DRAW(sweep, lab.sim.READER, 0, owners, 24).reshape(2, 2, 12)
        margin = min(
            margin, float(np.min(abs(uniforms - probabilities[0, :, None, :])))
        )
        clicks = (
            (uniforms < probabilities[:, :, None, :]) @ (1 << np.arange(12))
        ).astype("<u2")
        np.testing.assert_array_equal(banks, np.broadcast_to(banks[0], banks.shape))
        np.testing.assert_array_equal(clicks, np.broadcast_to(clicks[0], clicks.shape))
        date = sweep + 1
        if f"sign{date}" in capture:
            original = np.frombuffer(
                bytes.fromhex(capture[f"sign{date}"]), "u1"
            ).reshape(2, 33)
            np.testing.assert_array_equal(banks[0], original[:, [*range(30), 31]])
        if f"click{date}" in capture:
            original = np.frombuffer(
                bytes.fromhex(capture[f"click{date}"]), "<u2"
            ).reshape(2, 2)
            np.testing.assert_array_equal(clicks[0], original)
        for i, digest in enumerate(transcripts):
            digest.update(banks[i].tobytes() + clicks[i].tobytes())

    assert max(max_prob_error, max_click_error) < min(5e-11, margin)
    return {
        "sweeps": SWEEPS,
        "distinct_replayed_sign_bits_per_arm": 61 * 8 * SWEEPS,
        "replayed_detector_bits_per_arm": 48 * SWEEPS,
        "captured_sign_bytes_checked_with_shared_copies": 186,
        "captured_detector_bits_checked": 240,
        "all_records_equal": True,
        "transcript_sha256": {
            arm: d.hexdigest() for arm, d in zip(ARMS, transcripts, strict=True)
        },
    }


def winding_reader(potentials, cycle):
    """Paired X/Y fringe probabilities of a calibrated unit-charge route comparison."""
    # The common longitudinal part cancels by incidence. Reverse winding is
    # the inverse path as in the finite U(1) theorem.
    phase = potentials[:, 2] @ cycle
    np.testing.assert_allclose(phase, [0, pi / 3, -pi / 3], atol=2e-13, rtol=0)
    variants = np.array([phase[0], phase[1], phase[2], -phase[1], 0])
    probabilities = (1 + np.stack((np.cos(variants), np.sin(variants)), axis=1)) / 2
    n = 65_536
    counts = np.array(
        [
            np.random.default_rng(seed).binomial(n, probabilities)
            for seed in (6396870, 6396871)
        ]
    )
    # Union bound over two stations, five arm choices and two quadratures.
    half_width = np.sqrt(np.log(2 * counts.size / 0.01) / (2 * n))
    np.testing.assert_array_less(abs(counts / n - probabilities), half_width)
    assert np.all(counts[:, 1, 1] / n - half_width > 0.5)
    assert np.all(counts[:, 2, 1] / n + half_width < 0.5)
    return {
        "winding_native_ports": [*TRIANGLE, TRIANGLE[0]],
        "arms": [
            "zero_current",
            "plus_cycle",
            "minus_cycle",
            "reversed_winding",
            "clear_blank",
        ],
        "face_phases_radians": np.round(variants, 12).tolist(),
        "quadrature_plus_probabilities_X_Y": np.round(probabilities, 12).tolist(),
        "fresh_scale_per_station_and_quadrature": n,
        "station_plus_counts": counts.tolist(),
        "simultaneous_99_probability_half_width": round(float(half_width), 12),
    }


def run():
    owners, words, first_stocks, digest = enrolled()
    archive = json.loads(lab.RECEIPT.read_text())
    charge = charge_readout(first_stocks[0, lab.PORTS[0]])
    q = charge["source_minus_clear_reference_coulomb_units"]
    assert q == 1
    mapping = lean_labels(cell())
    boundary, curl, cycle = geometry(mapping)
    potentials, field_record = fields(q, boundary, curl, cycle)
    zero, _ = fields(0, boundary, curl, cycle)
    np.testing.assert_array_equal(zero, 0)
    return {
        "archive_uri": archive["uri"],
        "archive_etag": archive["etag"],
        "capture_sha256": digest,
        "rows_and_ports": list(map(list, zip(lab.ROWS, lab.PORTS))),
        "source_unit": charge,
        "native_to_Lean_port_map": [int(p) for p in mapping],
        "finite_source_and_field_controls": field_record,
        "ordinary_records": archived_tape(
            owners, words, archive["capture"], potentials
        ),
        "independent_winding_control": winding_reader(potentials, cycle),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = run()
    if args.write:
        RECEIPT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    elif report != json.loads(RECEIPT.read_text()):
        raise SystemExit("Dressed-flux replay differs from saved receipt")
    print(
        "Verified identical 1,000-date archives and independently resolved opposite winding controls."
    )
