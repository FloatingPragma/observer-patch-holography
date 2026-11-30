"""Read absorption and its local work supply on the two-hop optical route."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...mass_calibration_leptons.bridge_work import COLD_STORE, LEVELS, store_lift
from .. import photon_routes_held as held
from .. import photon_routes_replay as routes


RECEIPT = Path(__file__).with_name("receipt.json")
TOL = 2e-12
SHOTS = 2**19
NATIVE_COUNT = 3


def calibration(owner):
    """Read a clear three-rung standard on independent local reference stocks."""
    edge = next(
        e for e in law.LABELLING if all(not (owner["sector_word"] >> p & 1) for p in e)
    )
    phi = np.sqrt(4 * NATIVE_COUNT / 8)
    gamma, delta = law.cell_seam_terms(edge)
    phases, basis = np.linalg.eigh(
        (-law.THETA * (1j * phi * gamma + phi**2 * delta))[:3, :3]
    )
    gap = float(phases[1] - phases[0])
    rotation = routes.rotation_bank(*edge)[NATIVE_COUNT, 0]
    np.testing.assert_allclose(
        rotation @ basis, basis * np.exp(-1j * phases), rtol=0, atol=TOL
    )
    np.testing.assert_allclose(np.diff(phases), gap, rtol=0, atol=TOL)
    rng = np.random.default_rng([91417, owner["row"]])
    readings = []
    # Four owners, two adjacent gaps and two quadratures at each owner.
    probability_error = np.sqrt(np.log(2 * 16 / 0.01) / (2 * SHOTS))
    phase_error = np.arcsin(2 * np.sqrt(2) * probability_error)
    for low in (0, 1):
        high = low + 1
        wave = rotation @ ((basis[:, low] + basis[:, high]) / np.sqrt(2))
        analyzers = [
            (basis[:, low] + q * basis[:, high]) / np.sqrt(2) for q in (1, -1j)
        ]
        p = [float(abs(np.vdot(v, wave)) ** 2) for v in analyzers]
        counts = rng.binomial(SHOTS, p)
        phase = np.angle((2 * counts[0] / SHOTS - 1) + 1j * (2 * counts[1] / SHOTS - 1))
        assert abs(phase - gap) <= phase_error
        readings.append(
            {
                "plus_counts_x_y": counts.tolist(),
                "measured_gap_rad": round(float(phase), 9),
            }
        )
    return basis, {
        "owner": owner["row"],
        "internal_reference_seam": list(edge),
        "minus_count": NATIVE_COUNT,
        "model_gap_rad": round(gap, 9),
        "shots_per_quadrature": SHOTS,
        "simultaneous_99pct_halfwidth_rad": round(float(phase_error), 9),
        "adjacent_gap_readings": readings,
    }


def source_work(source_turn, basis, source_edge):
    """Read the skipped turn with a metered repetition, separate from propagation."""
    ((before, after, count),) = source_turn
    turn = routes.rotation_bank(*source_edge)[count, 0]
    np.testing.assert_allclose(turn @ before, after, rtol=0, atol=TOL)
    energy_turn = basis.conj().T @ turn @ basis
    initial = abs(basis.conj().T @ before) ** 2
    check_store = store_lift(energy_turn)
    final_prob = (abs(check_store[:, COLD_STORE::LEVELS]) ** 2 * initial).reshape(
        3, LEVELS, 3
    )
    material_in = np.arange(3)[None, None, :]
    material_out = np.arange(3)[:, None, None]
    store_out = np.arange(LEVELS)[None, :, None]
    material_loss = material_in - material_out
    collected_at_source_store = store_out - COLD_STORE
    np.testing.assert_array_equal(
        final_prob * (material_loss - collected_at_source_store), 0
    )
    np.testing.assert_allclose(final_prob.sum(), 1, rtol=0, atol=TOL)
    return {
        "booked_minus_count": count,
        "probability_source_loses_a_rung_or_more_to_its_local_turn_store": round(
            float(np.sum(final_prob * (material_loss > 0))), 9
        ),
        "mean_source_loss_rungs": round(float(np.sum(material_loss * final_prob)), 9),
        "parked_source_loss_and_turn_store_reading_rungs": [0, 0],
    }


def word_meter():
    """Calibrate a ground-state pickup and local work store for every eight-bit word."""
    # A negative copy instructs one separate pickup to gain a rung. Its only
    # interaction is with its own local work store.
    flip = np.eye(3)[:, [1, 0, 2]]
    operators = (store_lift(np.eye(3)), store_lift(flip))
    panels = {}
    for store_in in (COLD_STORE, 0):
        transitions = []
        for op in operators:
            (final,) = np.flatnonzero(abs(op[:, store_in]) ** 2 > 1 - TOL)
            meter, store = divmod(int(final), LEVELS)
            transitions.append((meter, store_in - store))
        readings = {}
        for mask in range(256):
            gain, supplied = map(
                sum, zip(*(transitions[(mask >> i) & 1] for i in range(8)))
            )
            expected = mask.bit_count() if store_in == COLD_STORE else 0
            assert gain == supplied == expected
            readings[mask] = (gain, supplied, gain - supplied)
        panels[store_in] = readings
    return panels[COLD_STORE], panels[0]


def clear_path(word, starts, ends):
    available = {i for i in range(12) if not (word >> i & 1)}
    assert {starts, ends} <= available
    paths = [(starts,)]
    visited = {starts}
    for path in paths:
        if path[-1] == ends:
            return path
        neighbors = sorted(
            q if p == path[-1] else p for p, q in law.LABELLING if path[-1] in (p, q)
        )
        for port in neighbors:
            if port in available - visited:
                paths.append((*path, port))
                visited.add(port)
    raise RuntimeError("The enrolled clear ports must have a clear internal path")


def retained_panel(relay_length, *, source_excited, final_contact):
    """Prepare one matched rung and supply two retained comparisons plus a local relay."""
    # Indices through the pickup record the location of one excitation.
    # The final index denotes the all-ground blank.
    source, pickup = 0, relay_length + 2
    quiet = pickup + 1
    probabilities = {}
    for first, second in product((1, -1), repeat=2):
        a = [Fraction(0)] * (quiet + 1)
        a[source if source_excited else quiet] = 1
        for p, q, sign in ((0, 1, first), (relay_length, relay_length + 1, second)):
            if p == relay_length:
                for i in range(1, relay_length):
                    a[i], a[i + 1] = a[i + 1], a[i]
                if not final_contact:
                    # A blocked booking records a single deterministic no-turn.
                    if second == -1:
                        a = [Fraction(0)] * len(a)
                    break
            swapped = a.copy()
            swapped[p], swapped[q] = swapped[q], swapped[p]
            a = [
                (own + sign * exchange) / 2
                for own, exchange in zip(a, swapped, strict=True)
            ]
        # Calorimetry swaps the receiving stock with a ground pickup in the same
        # rung chart. Both clocked occupation records commute with total rungs.
        a[relay_length + 1], a[pickup] = a[pickup], a[relay_length + 1]
        assert a[quiet if source_excited else source] == 0
        probabilities[str((first, second))] = {
            "all_outcomes": sum(v**2 for v in a),
            "source_lost_and_pickup_gain_and_no_supply": a[pickup] ** 2,
        }
    assert sum(x["all_outcomes"] for x in probabilities.values()) == 1
    return {
        key: {column: float(v) for column, v in row.items()}
        for key, row in probabilities.items()
    }


def retained_control(relay_length):
    result = {}
    for key, source, final_contact, intended in (
        ("excited_source", True, True, 0.25),
        ("ground_blank", False, True, 0),
        ("disconnected_final_contact", True, False, 0),
    ):
        probabilities = retained_panel(
            relay_length, source_excited=source, final_contact=final_contact
        )
        joint = sum(
            events["source_lost_and_pickup_gain_and_no_supply"]
            for events in probabilities.values()
        )
        assert joint == intended
        result[key] = {"per_sign_word": probabilities, "joint_probability": joint}
    return result


def run():
    topology = json.loads(routes.CENSUS.read_bytes())
    design = json.loads(held.DESIGN.read_bytes())
    for key, path in (
        ("route_census_sha256", routes.CENSUS),
        ("archived_ranges_sha256", routes.SOURCE),
        ("exploratory_response_sha256", routes.RESULT),
    ):
        assert sha256(path.read_bytes()).hexdigest() == design["source"][key]
    owners = topology["enrolled_owners"]
    links = topology["enrolled_links"]
    donor = next(i for i, owner in enumerate(owners) if owner["role"] == "donor")
    bridge = next(i for i, owner in enumerate(owners) if owner["role"] == "receiver")
    first = next(e for e in links if e[:2] == [donor, bridge])
    source_port, bridge_in = first[4:6]
    source_edge = max(e for e in law.LABELLING if source_port in e)
    leaves = []
    for i, (a, b, _, _, p, q, active) in enumerate(links):
        if not active and bridge in (a, b):
            leaf, leaf_port, bridge_out = (b, q, p) if bridge == a else (a, p, q)
            path = clear_path(owners[bridge]["sector_word"], bridge_in, bridge_out)
            assert not (owners[leaf]["sector_word"] >> leaf_port & 1)
            gates = routes.rotation_bank(p, q)
            np.testing.assert_allclose(
                gates, np.broadcast_to(np.eye(3), gates.shape), rtol=0, atol=TOL
            )
            control = retained_control(len(path))
            leaves.append((i, leaf, leaf_port, path, control))
    assert len(leaves) == 2
    calibrations = dict(
        (index, calibration(owners[index]))
        for index in (donor, bridge, *(k[1] for k in leaves))
    )
    assert len({value[1]["model_gap_rad"] for value in calibrations.values()}) == 1
    reads, exhausted = word_meter()
    starts = tuple(s - 1 for s in design["held_parked_sweeps"])
    trials = []

    def record_booking(
        *,
        start,
        lag,
        source_turn,
        native,
        parked,
        disconnected,
        disconnected_parked,
        probabilities,
        parked_probabilities,
        disconnected_probabilities,
        disconnected_parked_probabilities,
        clocks,
        native_material,
        parked_material,
    ):
        if source_turn is not None:
            trials.append(
                {
                    "parked_sweep": start,
                    "metered_source": source_work(
                        source_turn, calibrations[donor][0], source_edge
                    ),
                    "paired_remote_bookings": [],
                }
            )
        for i, leaf, port, _, _ in leaves:
            assert disconnected[i] == disconnected_parked[i]
            assert disconnected_probabilities[i] == disconnected_parked_probabilities[i]
            native_word = int(native[i])
            parked_word = int(parked[i])
            native_read, parked_read = reads[native_word], reads[parked_word]
            assert native_read[2] == parked_read[2] == 0
            assert exhausted[native_word] == exhausted[parked_word] == (0, 0, 0)
            basis = calibrations[leaf][0]
            native_levels = abs(basis.conj().T @ native_material[leaf, port]) ** 2
            parked_levels = abs(basis.conj().T @ parked_material[leaf, port]) ** 2
            np.testing.assert_array_equal(native_levels, parked_levels)
            trials[-1]["paired_remote_bookings"].append(
                [
                    int(owners[leaf]["row"]),
                    lag,
                    round(float(clocks[leaf]), 7),
                    native_word,
                    parked_word,
                    int(disconnected[i]),
                    *native_read,
                    *parked_read,
                    round(float(8 * (parked_probabilities[i] - probabilities[i])), 9),
                    *np.round(native_levels, 9).tolist(),
                ]
            )

    route = routes.run(starts, record_booking=record_booking)
    assert len(trials) == len(starts)
    summary = {}
    for _, leaf, leaf_port, path, control in leaves:
        row = owners[leaf]["row"]
        changes = Counter()
        native_total, parked_total = 0, 0
        for trial in trials:
            events = [
                event for event in trial["paired_remote_bookings"] if event[0] == row
            ]
            assert len(events) == routes.LAGS
            changes["blocks_with_different_shared_words"] += any(
                e[3] != e[4] for e in events
            )
            changes["blocks_with_different_raw_rung_gains"] += any(
                e[6] != e[9] for e in events
            )
            changes["remote_bookings_with_different_raw_rung_gains"] += sum(
                e[6] != e[9] for e in events
            )
            changes["changed_bit_reads"] += sum(
                (e[3] ^ e[4]).bit_count() for e in events
            )
            changes["remote_bookings_with_different_corrected_rung_gains"] += sum(
                e[8] != e[11] for e in events
            )
            native_total += sum(e[6] for e in events)
            parked_total += sum(e[9] for e in events)
        summary[row] = {
            **dict(changes),
            "all_paired_remote_bookings": len(starts) * routes.LAGS,
            "native_pickup_gains_and_supply_rungs": [native_total, native_total],
            "parked_pickup_gains_and_supply_rungs": [parked_total, parked_total],
            "different_bookings_with_disconnected_bridge": 0,
            "final_clear_port": leaf_port,
            "supplied_relay_inside_adjacent_owner": list(path),
            "supplied_retained_control": control,
        }
    return {
        "archived_ranges_sha256": sha256(routes.SOURCE.read_bytes()).hexdigest(),
        "route_topology_sha256": sha256(routes.CENSUS.read_bytes()).hexdigest(),
        "held_route_design_sha256": sha256(held.DESIGN.read_bytes()).hexdigest(),
        "original_distinct_comparison_bits_verified": route[
            "original_distinct_comparison_bits_checked"
        ],
        "original_terminal_bits_verified": route["original_terminal_bits_checked"],
        "source_and_bridge_rows": [owners[donor]["row"], owners[bridge]["row"]],
        "source_parked_seam": list(source_edge),
        "commissioned_clock_readings": [v[1] for v in calibrations.values()],
        "paired_remote_booking_columns": [
            "observer_row",
            "lag_sweeps",
            "observer_reference_visits_at_close",
            "native_word",
            "parked_word",
            "disconnected_common_word",
            "native_pickup_gain",
            "native_supply_debit",
            "native_corrected_gain",
            "parked_pickup_gain",
            "parked_supply_debit",
            "parked_corrected_gain",
            "expected_raw_rung_difference_parked_minus_native",
            "common_ground_probability",
            "common_middle_probability",
            "common_upper_probability",
        ],
        "word_control": {
            "all_tested_byte_values": len(reads),
            "blank_replays_same_gain_and_store_debit_for_same_word": True,
            "exhausted_local_supply_pickup_gain": 0,
        },
        "two_hop_readers": summary,
        "trials": trials,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    payload = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(payload)
    elif json.loads(RECEIPT.read_text()) != json.loads(payload):
        raise SystemExit(
            "Two-hop optical work readings differ from the recorded receipt"
        )
    print(json.dumps(result["two_hop_readers"], indent=2))
