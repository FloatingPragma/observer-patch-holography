"""Compare a running stock hand, station clocks and independently timed controls.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""

import argparse
import json
from math import asin, atan2, log, pi, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.linalg import expm

from model.experiments.joined_seam.replay import KAPPA
from model.experiments.joined_seam.running_clock import certify_lift, material_rate
from ....experiments.neutral_current.native_preparation import NativePreparation, build_table
from ...row_02.reservoir_phase import LABELS, path_embedding, source
from .carried_hand import A, B, PARTNER, BIT_ORDER, HERE, IDENTITY, PAULI, SHOTS, TICK
from .carried_hand import auth, plan, station_bank, transport

OUT = HERE / "running-attachment.json"
X, Y, Z = PAULI
START = np.array([1, 0], complex)
BOUND = sqrt(2 * log(2 * 140 / .01) / SHOTS)
ANGLE_BOUND = asin(sqrt(2) * BOUND)


def carry(initial, word, running, generator):
    """One occupied stock with a hand. Vacant hand factors are spectators."""
    state = initial.copy()
    for i, j in word:
        exchange = np.zeros((4, 4), complex)
        exchange[np.ix_([i, j], [i, j])] = KAPPA * IDENTITY + (IDENTITY - X) / 2
        joint = np.kron(exchange, IDENTITY)
        hand = np.kron(np.eye(4), generator if running else np.zeros_like(generator))
        np.testing.assert_allclose(joint @ hand, hand @ joint, atol=1e-14, rtol=0)
        half_gate = expm(-.5j * pi * (joint + hand))
        # Check the generator, not just the final swap permutation.
        expected_half = np.kron(expm(-.5j * pi * exchange),
                                expm(-.5j * pi * generator) if running else IDENTITY)
        np.testing.assert_allclose(half_gate, expected_half, atol=2e-14, rtol=0)
        state = half_gate @ half_gate @ state
    return state


def read_hand(rng, state, address, heralds):
    ports = slice(0, 2) if address == A else slice(2, 4)
    observed = state.reshape(4, 2)[ports]
    hand = observed.T @ observed.conj()
    occupancy = np.trace(hand).real
    assert abs(occupancy - 1) < 5e-14
    settings = []
    means = []
    for hand_axis in (Z, X):
        h = np.trace(hand @ hand_axis).real / occupancy
        bank = []
        for weak_axis, substates in zip(PAULI, heralds):
            weak_reads = {(a, b): np.trace((IDENTITY + a * weak_axis) / 2 @
                                          substates[LABELS.index(b)]).real
                          for a in (-1, 1) for b in (-1, 1)}
            probabilities = [occupancy * (1 + sign * h) / 2 * weak_reads[a, b]
                             for sign, a, b in BIT_ORDER]
            p = np.clip([*probabilities, 1 - occupancy], 0, 1)
            p[p < 1e-14] = 0
            counts = rng.multinomial(SHOTS, p / p.sum()).tolist()
            bank.append(counts)
        means.append(sum(sign * n for (sign, _, _), n in zip(BIT_ORDER, bank[2][:8])) / SHOTS)
        settings.append(bank)
    return {"observer": address, "joint_counts_for_hand_ZX_and_weak_XYZ": settings,
            "hand_cosine_and_sine": means}


def reference_control(rng, generator, pulses):
    """Prepare a faithful reference independently of the pulse clock."""
    eigenvalues, basis = np.linalg.eigh(generator)
    beta = 2.
    weights = np.exp(-beta * eigenvalues)
    weights /= weights.sum()
    counts = rng.multinomial(SHOTS, weights)
    gap = log(counts[0] / counts[1])
    # Gibbs reference: rho^(iu) = scalar times exp(-i beta u K).
    # Use the independently read eigenpopulations for the modular hand.
    u = pulses * TICK / beta
    modular = basis @ np.diag(np.exp(1j * u * np.log(counts / SHOTS))) @ basis.conj().T
    predicted = [np.vdot(modular @ START, axis @ modular @ START).real for axis in (Z, X)]
    tracial = np.exp(1j * u * log(.5)) * START
    return {"declared_beta_in_inverse_program_units": beta,
            "reference_energy_sign_counts_low_high": counts.tolist(),
            "log_population_gap": gap, "modular_parameter_for_state_readout": u,
            "program_pulses_for_independent_hand": pulses,
            "modular_prediction_for_Z_and_X": predicted,
            "tracial_reference_Z_and_X": [np.vdot(tracial, axis @ tracial).real for axis in (Z, X)]}


def radar_controls(rate):
    """Exactly specified light receipts on a supplied affine geometry."""
    pairs = {"coincident": ((0, 0), (30, 30)),
             "moving": ((0, 0), (12, 48)),
             "reverse_motion": ((0, 0), (48, 12))}
    report = {}
    for name, (launch, arrival) in pairs.items():
        du, dv = (b - a for a, b in zip(launch, arrival))
        station = (du + dv) / 2
        clock = sqrt(du * dv)
        assert clock == 2 * sqrt((du / 2) * (dv / 2))
        # Null components transform inversely under a boost. Additivity is
        # tested at the midpoint of this affine segment.
        assert clock == sqrt((du * 2) * (dv / 2))
        assert station == 30
        report[name] = {"supplied_station_emission_return_pulses": [launch, arrival],
                        "station_elapsed_pulses": station,
                        "proper_elapsed_pulses_from_receipts": clock,
                        "program_hand_phase": 2 * rate * TICK * station,
                        "proper_time_hand_phase": 2 * rate * TICK * clock}
    assert report["moving"]["proper_elapsed_pulses_from_receipts"] == 24
    assert abs(report["moving"]["program_hand_phase"] -
               report["moving"]["proper_time_hand_phase"]) > 1
    return report


def run(raw):
    booking, heralds = source()
    assert booking == (A, B, PARTNER)
    path_embedding()
    assert np.max(abs(heralds.sum(axis=1) - IDENTITY / 2)) < 1e-14
    rails, word = plan(raw)
    routing = transport(word)
    lift = certify_lift()
    rate = material_rate()
    coefficient = float(rate)
    generator = coefficient * Y
    rng = np.random.default_rng(2026120331)

    # Nontrivial routing amplitudes stay coherent. The hand is a separate
    # factor of the tagged stock. Its on-site generator is active on
    # spectator ports too, including when the stock is outside the active seam.
    orbital = np.array([1, 1j, 0, 0]) / sqrt(2)
    initial = np.kron(orbital, START)
    operating = carry(initial, word, True, generator)
    parked = carry(initial, word, False, generator)
    ticks = 6 * len(word)

    def hold(state, pulses):
        return np.kron(np.eye(4), expm(-1j * pulses * TICK * generator)) @ state

    np.testing.assert_allclose(operating, hold(np.kron(routing @ orbital, START), ticks),
                               atol=5e-14, rtol=0)
    np.testing.assert_allclose(parked, np.kron(routing @ orbital, START), atol=5e-14, rtol=0)
    stages = {"launch": (initial, A, 0), "source_rate_calibration": (hold(initial, 4), A, 4),
              "station_match": (hold(initial, ticks), A, ticks),
              "booked_crossing": (operating, B, ticks), "parked_crossing": (parked, B, ticks),
              "post_arrival_hold": (hold(operating, 4), B, ticks + 4)}
    stations = station_bank(rng, {name: values[2] for name, values in stages.items()})
    rows = {}
    for name, (state, address, pulses) in stages.items():
        row = read_hand(rng, state, address, heralds)
        assert all(n == 0 for bank in row["joint_counts_for_hand_ZX_and_weak_XYZ"]
                   for axis in bank for (_, a, b), n in zip(BIT_ORDER, axis[:8]) if a == b)
        phase = 2 * coefficient * TICK * (0 if name == "parked_crossing" else pulses)
        np.testing.assert_allclose(row["hand_cosine_and_sine"], [np.cos(phase), np.sin(phase)],
                                   atol=BOUND, rtol=0)
        row["station_reads"] = stations["decoded_records"][name]
        row["material_phase_modulo_full_turn"] = atan2(*row["hand_cosine_and_sine"][::-1])
        rows[name] = row

    launch = rows["launch"]["material_phase_modulo_full_turn"]
    observed_rate = (rows["source_rate_calibration"]["material_phase_modulo_full_turn"] - launch) / 4
    rate_error = 2 * ANGLE_BOUND / 4
    assert abs(observed_rate - 2 * coefficient * TICK) < rate_error
    for name, row in rows.items():
        station_pulses = row["station_reads"][0]["read_elapsed_pulses"]
        phase = launch + (0 if name == "parked_crossing" else observed_rate * station_pulses)
        np.testing.assert_allclose(row["hand_cosine_and_sine"], [np.cos(phase), np.sin(phase)],
                                   atol=.04, rtol=0)
    np.testing.assert_allclose(rows["station_match"]["hand_cosine_and_sine"],
                               rows["booked_crossing"]["hand_cosine_and_sine"], atol=2 * BOUND, rtol=0)
    replacement_heralds = np.array([[IDENTITY / 4, np.zeros((2, 2)), IDENTITY / 4]] * 3)
    replacement = read_hand(rng, operating, B, replacement_heralds)
    assert any(n for m in replacement["joint_counts_for_hand_ZX_and_weak_XYZ"]
               for setting in m for (_, a, b), n in zip(BIT_ORDER, setting[:8]) if a == b)
    reference = reference_control(rng, generator, ticks)
    np.testing.assert_allclose(reference["modular_prediction_for_Z_and_X"],
                               rows["booked_crossing"]["hand_cosine_and_sine"], atol=.04, rtol=0)
    return {"scope": "Commissioned 14-level running-hand lift on an authenticated Level 202 booking. "
                     "Radar receipts are independent affine geometry controls.",
            "archive": raw, "source_vacancy_partner": booking, "local_ports": rails,
            "swap_word": word, "certified_local_lift": lift, "onsite_generator_Y": str(rate),
            "shots_per_setting": SHOTS, "joint_sign_order_hand_active_partner_then_missing": BIT_ORDER,
            "detected_hand_simultaneous_sign_error_bound": BOUND,
            "independent_hold_phase_rate_per_station_pulse": observed_rate,
            "hold_phase_rate_error_bound_per_station_pulse": rate_error,
            "observer_hand_and_tag_records": rows, "replacement_tag_control": replacement,
            "faithful_modular_reference_control": reference,
            "declared_affine_radar_controls": radar_controls(coefficient)}


def audit_native():
    """Decode timing fields from the untouched input settings of the C++ kernel."""
    with TemporaryDirectory(prefix="rs-clock-audit-") as name:
        scratch = Path(name)
        table = build_table(scratch)
        contract = json.loads((scratch / "table-contract.json").read_text())
        chart = 6 * np.array(contract["pulse_count_per_chart"])
        setting = np.array([sum(1 if signed > 0 else 11 for _, signed in trial)
                            for trial in contract["trials"]])
        results = []
        for level in (1, 2):
            pilot = NativePreparation(scratch, table, level, release="20261201-coupled-v2")
            rows = pilot.untreated
            grants = rows[rows[:, 22] == 1].astype(np.int64)
            expected = chart[grants[:, 24]] + setting[grants[:, 29]] + 12
            recorded = grants[:, 40] + 256 * grants[:, 41]
            returned = grants[:, 42] + 256 * grants[:, 43]
            np.testing.assert_array_equal(recorded, expected)
            np.testing.assert_array_equal(returned, expected + chart[grants[:, 24]])
            assert len(grants) > 0
            results.append({"level": level, "observers": len(rows), "grants_compared": len(grants),
                            "row_digest": pilot.untreated_hash})
        return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--material", type=Path)
    parser.add_argument("--ports", type=Path)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--native", action="store_true")
    args = parser.parse_args()
    assert bool(args.material) == bool(args.ports)
    assert args.material or not args.write
    saved = json.loads(OUT.read_text()) if OUT.exists() else None
    raw = auth(args.material, args.ports) if args.material else saved["archive"]
    result = run(raw)
    if args.native or args.write:
        result["production_station_pulse_audit"] = audit_native()
    else:
        result["production_station_pulse_audit"] = saved["production_station_pulse_audit"]
    data = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(data)
    else:
        assert OUT.read_text() == data, "Stored running clock records differ"
    print("Same-tag running clock, parked control and recorded station comparisons verified.")
