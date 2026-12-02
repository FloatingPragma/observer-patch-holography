"""Test a zero-curvature relay and two de Sitter relays against the v3 clock records."""
import argparse
from functools import cache
from hashlib import sha256
import json
from math import cos, dist, log, pi, sin, sqrt
from pathlib import Path

from . import clocked_waist_ambiguity as waist
from .read_beacon_evidence import read as read_beacon, require


HERE = Path(__file__).resolve().parent
CLOCKS = HERE.parents[1] / "v3/clocks"
RESULT = HERE / "clock-curvature-test.json"


def flat_flight_times(home, owners):
    """Place static stations in Minkowski space on the same areal shell as the R=4 example."""
    others = sorted(set(owners) - {home})
    radius = 4 * waist.SHELL_FRACTION
    positions = {home: (0, 0, 0)}
    for i, owner in enumerate(others):
        z = 1 - 2 * (i + 0.5) / len(others)
        transverse = sqrt(1-z*z)
        angle = i * pi * (3-sqrt(5))
        positions[owner] = (radius*transverse*cos(angle), radius*transverse*sin(angle), radius*z)

    @cache
    def flight(source, receiver):
        return dist(positions[source], positions[receiver])

    return flight


def compare_clock_counts(material_hash):
    """Recalculate the held-out count test from the measured frequency and the published bins."""
    sample_path = CLOCKS / "stock-spectroscopy.json"
    sample = json.loads(sample_path.read_text())
    fitted = json.loads((CLOCKS / "frequency-transfer.json").read_text())
    source = fitted["reference"]
    target = fitted["target"]
    require(sample["runs"]["level202_r3000"]["material_rows_sha256"] == material_hash,
            "The clock and relay experiments use different material archives")
    require(sha256(sample_path.read_bytes()).hexdigest() == fitted["input_sha256"],
            "Clock calibration input changed")
    rate = source["estimated_radians_per_exposure_unit"]
    low, high = source["allowed_rate_intervals_0_to_12"][0]
    half_width = max(rate-low, high-rate)
    unit = pi/6
    swing = 1/(4*sqrt(3))
    bound_log = log(2 * fitted["reference_and_target_quadratures"] / 0.01)
    groups = [group for group in sample["groups"] if group["carrier"] == "level202_r3000"]
    comparison = []
    for multiplier in (1.0, 0.999, 1.001):
        changed = 0
        tested = 0
        for group in groups:
            for exposure, count, cosine, sine in group["bins_exposure_preparations_cosine_sine"]:
                phase = exposure * unit * rate * multiplier
                # The first term bounds count sampling. The second propagates the L10 rate enclosure.
                error = sqrt(bound_log/(2*count)) + swing*unit*exposure*multiplier*half_width
                for hits, predicted in ((cosine, cos(phase)), (sine, sin(phase))):
                    tested += 1
                    changed += abs(hits/count - (1/6 + swing*predicted)) > error
        comparison.append({"rate_multiplier": multiplier, "clock_counts_outside_bound": changed})
    require(tested == target["tested_quadratures"] and
            [r["clock_counts_outside_bound"] for r in comparison] ==
            [r["quadratures_outside_predictive_bound"] for r in target["predictions"]],
            "Independent target count comparison differs from the released transfer")
    return {
        "level202_native_bookings": target["acquisitions_per_arm"],
        "held_out_clock_counts": tested,
        "level202_to_level10_rate_interval_joint_99": target["common_target_to_reference_frequency_ratio_intervals"][0],
        "registered_booked_hand_turns_per_pulse": source["cycles_per_booked_pi_over_6_pulse"],
        "detector_model": "At fixed booked exposure e the two probabilities are 1/6 + (cos,sin)(e*pi*rate/6)/(4*sqrt(3)). The candidate metric does not enter either observable.",
        "count_controls": comparison,
        "sampling_scope": "Count and frequency bounds have simultaneous 99% coverage under the registered source and target detector sampling model and on the registered frequency branch.",
    }


def full_inputs(material):
    import numpy as np
    from ..row_30.cross_level import central_reads, enrolled_graph, level202_rows

    folder = waist.RUNS / "level202-r3000"
    run = json.loads((folder / "level202-central.json").read_text())
    home = int(run["observer_native_address"]) - int(run["key_offset_base"])
    archived = central_reads(folder / run["journal"], run, max_version=waist.STOP)
    material_at = level202_rows(material, run)

    def row(owner):
        return material_at(np.uint64(owner))

    neighbors = enrolled_graph(row)
    depths = waist.inventory(home, neighbors)
    return run, home, archived, row, neighbors, depths


def extract_ball(run, home, archived, row, neighbors, depths):
    """Only a site strictly inside the outer shell consumes neighbours in the sixteen-round tip."""
    return {
        "schema": "reciprocal-seam-v3.level202.enrolled-journal-ball.v1",
        "scope": "Each owner contributes its native initial sharp reading and mutually enrolled local slots with peers inside the ball. Beyond-shell inputs cannot reach the central receiver through this version. Each first receipt is copied from the original central journal.",
        "last_version": waist.STOP,
        "central_key_offset": home,
        "observer_native_address": run["observer_native_address"],
        "journal_file_sha256": run["journal_file_sha256"],
        "inputs_sha256": {name: run["inputs_sha256"][name] for name in
                          ("keys.u64", "neighbors.u32", "core-mask.u8", "rows.u8")},
        "owner_columns": ["key_offset", "initial_sharp_reading", "enrolled_pairs_of_local_slot_and_peer_offset"],
        "enrolled_owners": [[owner, int(row(owner)[1][0]),
                             [[slot, peer] for slot, peer in sorted(neighbors(owner).items()) if peer in depths]]
                            for owner in sorted(depths)],
        "first_receipt_columns": ["origin_offset", "first_central_version", "ingress_slot", "sharp_reading"],
        "central_first_receipts": [[owner, *reading] for owner, reading in sorted(archived.items())],
    }


def compact_inputs(ball):
    original = json.loads((HERE / "clocked-waist-ambiguity.json").read_text())
    require(ball["schema"] == "reciprocal-seam-v3.level202.enrolled-journal-ball.v1" and
            ball["last_version"] == waist.STOP and
            ball["observer_native_address"] == original["receiver_native_address"] and
            ball["inputs_sha256"] == original["input_material_sha256"] and
            ball["journal_file_sha256"] == original["input_journal_sha256"],
            "Extract has different native source records")
    home = ball["central_key_offset"]
    loads = {key: value for key, value, _ in ball["enrolled_owners"]}
    edges = {key: dict(peers) for key, _, peers in ball["enrolled_owners"]}
    for key, value, peers in ball["enrolled_owners"]:
        require(value in (0, 1, 2) and len(peers) == len(edges[key]) and
                all(slot in (0, 1, 2) and other in edges and key in edges[other].values()
                    for slot, other in peers), "Invalid or one-sided comparison in the extract")
    archived = {key: (version, slot, sharp) for key, version, slot, sharp in ball["central_first_receipts"]}
    depths = waist.inventory(home, edges.__getitem__)
    require(len(depths) == len(ball["enrolled_owners"]) == len(ball["central_first_receipts"]) and
            set(depths) == set(loads) == set(archived), "Missing or duplicate origin in the bounded ball")
    # The common relay consumes just the initial sharp field at material byte zero.
    def row(key):
        return None, (loads[key],)

    return ball, home, archived, row, edges.__getitem__, depths


def audit(material=None, compact=None, export_compact=None):
    if material is not None:
        inputs = full_inputs(material)
        if export_compact is not None or compact is not None:
            ball = extract_ball(*inputs)
            if compact is not None:
                require(ball == json.loads(compact.read_text()), "Compact ball differs from the original archive")
            if export_compact is not None:
                export_compact.write_text(json.dumps(ball, indent=2, allow_nan=False) + "\n")
    else:
        require(compact is not None and export_compact is None, "Export requires original material")
    if compact is not None:
        inputs = compact_inputs(json.loads(compact.read_text()))
    run, home, archived, row, neighbors, depths = inputs
    original = json.loads((HERE / "clocked-waist-ambiguity.json").read_text())
    clock = compare_clock_counts(run["inputs_sha256"]["rows.u8"])
    beacon = read_beacon()
    require(beacon["central_offset"] == home, "Preselected beacon uses a different receiver")
    results = []
    for horizon in (None, 2, 4):
        # These are hypotheses about the unobserved geometry. Every branch reads the same
        # v3 sharp values, uses the same booked clock settings and makes the same next-appointment comparison.
        flight = (flat_flight_times(home, depths) if horizon is None else
                  waist.assigned_flight_times(home, depths, horizon))
        readings, successors, events, longest = waist.relay(home, depths, row, neighbors, flight)
        direct, pairs = waist.closed_paths(home, successors)
        digest = waist.transcript_digest(readings, direct, pairs)
        require(readings == archived and
                all(digest == previous["joint_observation_sha256"] for previous in original["curvature_models"]),
                "The geometry changes an archived tag or conditional return")
        direct_count = sum(duration is not None for _, duration in direct)
        require(events == original["original_events_in_tip_past"] and
                direct_count == sum(original["direct_returns"].values()) and
                2*len(pairs) == original["ordered_transverse_readings_compared"],
                "Different receiver window or different relay records")
        lapse = 1.0 if horizon is None else sqrt(1-waist.SHELL_FRACTION**2)
        inside_beacon = beacon["simultaneous_99_percent"][0] <= lapse <= beacon["simultaneous_99_percent"][1]
        results.append({
            "geometry": "Minkowski" if horizon is None else "static de Sitter",
            "hypothetical_horizon_radius_in_c_times_assigned_central_appointment_units": horizon,
            "hypothetical_lambda_in_inverse_squared_central_length_units": 0 if horizon is None else 3/horizon**2,
            "maximum_link_flight_in_central_appointment_units": round(longest, 9),
            "snapshot_available_by_next_comparison": longest < 1,
            "direct_and_transverse_transcript_sha256": digest,
            "held_out_booked_counts_outside_bound": clock["count_controls"][0]["clock_counts_outside_bound"],
            "static_lapse": round(lapse, 9),
            "static_lapse_within_preselected_beacon_interval_if_hands_are_proper": inside_beacon,
            # Flat diamonds have A(T)=pi*T^2 at c=1. In de Sitter, use the same specified T for both waists.
            "hypothetical_waist_area_ratio_A4_over_A2":
                4.0 if horizon is None else waist.waist_predictions(horizon)["second_to_first_waist_ratio"],
        })
    require(all(r["snapshot_available_by_next_comparison"] and
                r["static_lapse_within_preselected_beacon_interval_if_hands_are_proper"] for r in results),
            "At least one tested geometry is distinguished by the relay or the beacon comparison")
    return {
        "central_observer_native_address": run["observer_native_address"],
        "archived_journal_sha256": run["journal_file_sha256"],
        "level202_material_rows_sha256": run["inputs_sha256"]["rows.u8"],
        "last_central_journal_version": waist.STOP, "archived_sharp_readings": len(archived),
        "causal_events": events, "conditional_direct_returns": direct_count,
        "conditional_ordered_transverse_returns": 2*len(pairs),
        "booked_clock": clock,
        "preselected_beacon_offset": beacon["beacon_offset"],
        "preselected_beacon_7_mark_measured_phase_ratio": beacon["reference_hand_ratio"],
        "preselected_beacon_7_mark_ratio_joint_99": beacon["simultaneous_99_percent"],
        "beacon_attachment_assumptions": "Reading the separate seven-crest phase ratio as the static lapse would require a stationary beacon, the same freely propagating crests, and both local phase hands independently related to proper time with their relative clock duties known. The all-bookings frequency transfer does not test these local attachments.",
        "independently_measured_proper_shell_area": beacon["independently_measured_proper_shell_area"],
        "hypotheses": results,
        "scope": "Finite journal and conditional scheduled tags through version 16, booked source clocks at fixed local exposure, and a separate added beacon clock panel. Both 99% enclosures retain their own sampling scopes. No physical proper time, null connection, free-fall distance or horizon was assumed for the data. The example geometries test compatibility of these records, not manifold reconstruction of the whole v3 history.",
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("material", nargs="?", type=Path, help="Directory containing the four registered Level 202 material arrays")
    cli.add_argument("--compact", type=Path, help="Offline replay from the recorded ball. Supplying material too verifies the extract against the full archive.")
    cli.add_argument("--export-compact", type=Path, help="Extract the bounded ball from the four registered arrays and central journal")
    cli.add_argument("--verify", action="store_true")
    arguments = cli.parse_args()
    if arguments.material is None and (arguments.compact is None or arguments.export_compact is not None):
        cli.error("provide a material directory or --compact FILE; exporting requires a material directory")
    result = audit(arguments.material, arguments.compact, arguments.export_compact)
    if arguments.verify:
        require(result == json.loads(RESULT.read_text()), "Row 28 clock and curvature comparison changed")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
