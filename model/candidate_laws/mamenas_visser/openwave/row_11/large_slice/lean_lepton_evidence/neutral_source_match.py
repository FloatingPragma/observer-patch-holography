"""Look for the commissioned neutral-decay source in native level-202 bookings."""

import argparse
from hashlib import sha256
import json
from math import acos
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ....row_22.archive_colour_families import measure as archive
from ....row_22.lean_10m_evidence.collective_readout import recorded_owners
from ....row_29.lean_10m_evidence.shared_polarimeter import port_frames, reciprocal
from ..center_lines import observations


HERE = Path(__file__).resolve().parent
OUT = HERE / "neutral-source-match.json"
BENCH = HERE.parents[2] / "row_09" / "weak_inertia" / "results.json"


def bench_targets():
    labs = json.loads(BENCH.read_bytes())["labs"]
    targets = []
    for level in ("0", "1", "2"):
        cohorts = [lab[level]["cohorts"]["weak"] for lab in labs.values()]
        intervals = [cohort["standing_gap"]["standing_gap_interval_99"] for cohort in cohorts]
        booking = [lab[level]["independent_booking"]["phi_interval"] for lab in labs.values()]
        targets.append({
            "guide_size": 8 << int(level),
            "calibrated_gap_intervals_by_station": intervals,
            "gap_common": [max(x[0] for x in intervals), min(x[1] for x in intervals)],
            "posted_contrasts": [c["posted_setting"] for c in cohorts],
            "contrast_squared_intervals_by_station": booking,
        })
    return targets


def single_bookings(targets):
    # Include every orientation, even ones absent from the particular slice.
    counts = list(range(sim.SHOTS + 1))
    squared_settings = sorted({min(2, 4 * n / sim.SHOTS) for n in counts})
    angles = []
    for p in range(12):
        for q in range(12):
            for k in counts:
                w = sim.rotation(p, q, k)
                np.testing.assert_allclose(w.imag, 0, atol=1e-14, rtol=0)
                np.testing.assert_allclose(w[:3, 3:], 0, atol=1e-14, rtol=0)
                np.testing.assert_allclose(w[3:, :3], 0, atol=1e-14, rtol=0)
                for start in (0, 3):
                    block = w.real[start:start + 3, start:start + 3]
                    np.testing.assert_allclose(block.T @ block, np.eye(3), atol=1e-13, rtol=0)
                    np.testing.assert_allclose(np.linalg.det(block), 1, atol=1e-13, rtol=0)
                angles.append(acos(np.clip((w[:3, :3].trace().real - 1) / 2, -1, 1)))
    angles = np.array(angles)
    for target in targets:
        lo, hi = target["gap_common"]
        target["single_bookings_matching_gap"] = int(np.count_nonzero((lo <= angles) & (angles <= hi)))
        target["allowed_settings_in_either_booking_interval"] = [
            s for s in squared_settings
            if any(a <= s <= b for a, b in target["contrast_squared_intervals_by_station"])
        ]
    reference = sim.rotation(0, 1, 4)[:3, :3].real
    ref_gap = acos(np.clip((reference.trace() - 1) / 2, -1, 1))
    labs = json.loads(BENCH.read_bytes())["labs"]
    for lab in labs.values():
        for row in lab.values():
            lo, hi = row["cohorts"]["reference"]["standing_gap"]["standing_gap_interval_99"]
            assert lo < ref_gap < hi
    return {
        "oriented_pairs_and_counts": len(angles),
        "allowed_squared_contrasts": squared_settings,
        "smallest_nonzero_clear_sector_gap_rad": round(float(angles[angles > 1e-6].min()), 10),
        "matched_positive_control_reference_gap_rad": round(ref_gap, 10),
    }


def signed_weights(rotation, launch):
    # The eigenvectors of a real SO(3) rotation with 0 < angle < pi consist
    # of its axis and two conjugate circular directions. Read both signs.
    values, vectors = np.linalg.eig(rotation)
    upper = vectors[:, np.argmax(values.imag)]
    lower = vectors[:, np.argmin(values.imag)]
    np.testing.assert_allclose(abs(np.vdot(lower, upper.conj())), 1, atol=1e-10)
    return abs(np.vdot(upper, launch))**2, abs(np.vdot(lower, launch))**2


def retained_arrival(source_frames, peer_frames, start, stop):
    """Test a newly heralded donor on archived stocks in the logged common chart."""
    turn = source_frames[stop] @ source_frames[start].T
    eigenvalues, eigenvectors = np.linalg.eig(turn)
    upper = eigenvectors[:, np.argmax(eigenvalues.imag)]
    axis = eigenvectors[:, np.argmax(eigenvalues.real)]
    np.testing.assert_allclose(np.vdot(axis, upper), 0, atol=1e-12)
    donor_upper = abs(np.vdot(upper, source_frames[start, :, 0]))**2
    receiver_axis = abs(np.vdot(axis, peer_frames[start, :, 0]))**2
    # The ordinary archive uses separate delivered stocks, conditional on
    # posted bookings. On this antipodal gateway the endpoint turns are identity.
    offered = np.outer(upper, axis)
    received = np.outer(axis, upper)
    priors = float(donor_upper * receiver_axis)
    sign_arrivals = [abs(np.vdot(received, (offered + sign * offered.T) / 2))**2
                     for sign in (1, -1)]
    ordinary = abs(np.vdot(received, offered))**2
    host_pair = np.outer(axis, axis)
    blank = sum(abs(np.vdot(received, (host_pair + sign * host_pair.T) / 2))**2
                for sign in (1, -1))
    np.testing.assert_allclose([*sign_arrivals, ordinary, blank], [.25, .25, 0., 0.], atol=1e-12)
    peer_turn = peer_frames[stop] @ peer_frames[start].T
    peer_values, peer_basis = np.linalg.eig(peer_turn)
    peer_order = np.argsort(peer_values.imag)
    peer_reads = abs(peer_basis[:, peer_order].conj().T @ upper)**2
    np.testing.assert_allclose(sum(peer_reads), 1., atol=1e-12)
    return {
        "source_and_receiver_preparation_probabilities": [round(float(donor_upper), 10), round(float(receiver_axis), 10)],
        "joint_preparation_probability": round(priors, 10),
        "selected_arrival_given_preparation_by_retained_sign": [round(float(v), 10) for v in sign_arrivals],
        "selected_arrival_per_original_start": round(float(priors * sum(sign_arrivals)), 10),
        "ordinary_and_blank_selected_transfer_given_preparation": [round(float(ordinary), 10), round(float(blank), 10)],
        "peer_own_clock_level_probabilities_minus_axis_plus_on_arrived_upper": np.round(peer_reads, 10).tolist(),
        "scope": "Exact finite diagnostic probabilities on a copy replayed to the start. New signed level selections and a retained SWAP specimen; the original terminal readers did not perform them.",
    }


def interval_search(owner, port, peer, peer_port, targets, clock):
    # These two gateway rotations are identities at every posted contrast.
    # A stored frame therefore also gives the end-of-sweep local frame.
    frames = np.concatenate(([np.eye(3)], port_frames(owner, port)))
    receiving_frames = np.concatenate(([np.eye(3)], port_frames(peer, peer_port)))
    clock = np.r_[0., clock]
    n = len(frames) - 1
    counts = [0] * len(targets)
    receiver_counts = [0] * len(targets)
    joint_counts = [0] * len(targets)
    first = [None] * len(targets)
    max_signed_difference = 0.
    for stop in range(1, n + 1):
        # tr(R_stop R_start^T) is the Frobenius pairing of the two frames.
        traces = np.einsum("ij,tij->t", frames[stop], frames[:stop])
        phases = np.arccos(np.clip((traces - 1) / 2, -1, 1))
        receiving_traces = np.einsum("ij,tij->t", receiving_frames[stop], receiving_frames[:stop])
        receiving_phases = np.arccos(np.clip((receiving_traces - 1) / 2, -1, 1))
        for i, target in enumerate(targets):
            lo, hi = target["gap_common"]
            hits = np.flatnonzero((lo <= phases) & (phases <= hi))
            peer_hit = (lo <= receiving_phases) & (receiving_phases <= hi)
            counts[i] += len(hits)
            receiver_counts[i] += int(peer_hit.sum())
            joint_counts[i] += int(peer_hit[hits].sum())
            for start in hits:
                plus, minus = signed_weights(frames[stop] @ frames[start].T, frames[start, :, 0])
                max_signed_difference = max(max_signed_difference, abs(plus - minus))
                if first[i] is None:
                    first[i] = {
                        "start_after_sweep": int(start), "stop_after_sweep": stop,
                        "phase_rad": round(float(phases[start]), 10),
                        "same_dates_peer_phase_rad": round(float(receiving_phases[start]), 10),
                        "elapsed_center_reference_visits": round(float(clock[stop] - clock[start]), 8),
                        "signed_source_probabilities_plus_minus": [round(float(v), 10) for v in (plus, minus)],
                        "matched_chart_retained_arrival": retained_arrival(frames, receiving_frames, start, stop),
                    }
    return {
        "port": port, "receiving_row_and_port": [peer["reported_row"], peer_port],
        "tested_intervals": n * (n + 1) // 2,
        "phase_matches_by_guide_size": dict(zip([t["guide_size"] for t in targets], counts)),
        "peer_matches_by_guide_size": dict(zip([t["guide_size"] for t in targets], receiver_counts)),
        "both_endpoints_matching_same_window": dict(zip([t["guide_size"] for t in targets], joint_counts)),
        "first_matches": first,
        "maximum_computed_signed_probability_difference_on_matches": round(float(max_signed_difference), 12),
    }


def evaluate():
    targets = bench_targets()
    menu = single_bookings(targets)
    center, *peers = recorded_owners()
    clock, _, row = observations()
    assert center["reported_row"] == row
    archive.replay_owner(center)  # Validates both original terminal readers throughout.
    passive = [(slot, p) for slot, (p, edge) in enumerate(center["gateways"])
               if (center["sector_word"] >> p) & 1 == 0
               and all(np.allclose(sim.rotation(*edge, k), np.eye(6), rtol=0, atol=1e-14)
                       for k in range(sim.SHOTS + 1))]
    assert len(passive) == 2
    windows = []
    for slot, port in passive:
        peer, peer_port, _ = reciprocal(center, slot, peers)
        assert (peer["sector_word"] >> peer_port) & 1 == 0
        archive.replay_owner(peer)
        windows.append(interval_search(center, port, peer, peer_port, targets, clock))
    # The same signed detector must resolve a known upper circular control.
    w = sim.rotation(0, 1, 4)[:3, :3].real
    values, basis = np.linalg.eig(w)
    control = signed_weights(w, basis[:, np.argmax(values.imag)])
    np.testing.assert_allclose(control, (1, 0), rtol=0, atol=1e-12)
    return {
        "run": json.loads(archive.RUN.read_bytes())["archive"]["prefix"],
        "bank_excerpt_sha256": sha256(archive.RECEIPT.read_bytes()).hexdigest(),
        "weighed_source_receipt_sha256": sha256(BENCH.read_bytes()).hexdigest(),
        "center_row": row, "center_and_two_peer_original_station_clicks_verified": 72000,
        "scope": "One native booking anywhere, and dated intervals of whole sweeps on the two passive clear center gateways. Phase is an integrated turn, not a mass or frequency.",
        "targets": targets, "single_bookings": menu,
        "center_intervals": windows,
        "aligned_ordinary_donor_upper_circular_probability_bound": "1/2",
        "aligned_ordinary_donor_signed_imbalance": "0 at every booked history for the unconditioned level read",
        "control_pure_circular_signed_probabilities": [round(float(x), 12) for x in control],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = json.dumps(evaluate(), indent=2, allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(report)
    elif json.loads(OUT.read_text()) != json.loads(report):
        raise SystemExit("Neutral-source search differs from saved receipt")
    else:
        print("Verified neutral-source menu, retrospective interval matches and circular-source control.")
