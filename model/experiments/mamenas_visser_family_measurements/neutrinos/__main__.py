"""Neutral three-tag near/far experiment on one registered Mamenas–Visser cell."""

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.interval_echo.clock import material_replay
from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import federation
from model.experiments.interval_echo_clock.publication import SCHEDULE
from model.experiments.mamenas_visser.__main__ import rank_one
from model.experiments.mamenas_visser.clock_bridge import SEEDS
from model.experiments.mamenas_visser_defect_catalogue.particle_search.observer_histories import (
    swap_counts,
)

SEED = 807211
SHOTS = 1 << 20
BOOKING_SHOTS = 1 << 20
PATH = (0, 1, 8, 3)
ENERGY = (1, 2)
DIALS = np.array([0.0, 0.8, 1.9])
ARMS = ("native", "swap", "swap_phase")
HOST = law.SECTORS[0] / 3
RECEIPT = Path(__file__).with_name("results.json")
# At most 2,048 individual probability, signed-mean and effort contrast bounds.
# The calculation verifies the number of actual comparisons below.
LOG_FACTOR = np.log(2 * 2048 / 0.01)
R_RATE = float(np.sqrt(LOG_FACTOR / (2 * SHOTS)))
R_SIGNED = 2 * R_RATE


def tag_basis():
    def rotate(i, j, theta, phase=0.0):
        op = np.eye(3, dtype=complex)
        op[i, i] = op[j, j] = np.cos(theta)
        op[i, j] = np.sin(theta) * np.exp(-1j * phase)
        op[j, i] = -op[i, j].conjugate()
        return op

    return rotate(1, 2, 0.66) @ rotate(0, 2, 0.35, 0.95) @ rotate(0, 1, 0.56)


def clock(seed):
    tape = material_replay(federation(0), SCHEDULE, seed=seed)
    bits = [int(r["tick"]) for r in tape["local_events"]]
    if sum(bits) != tape["reunion"]["traveller"]:
        raise ArithmeticError("Traveller and reunion counters disagree")
    stop = np.flatnonzero(bits)[len(PATH) - 2]
    return bits[: stop + 1]


def bookings(rng, occupied):
    """Calibration stocks undergo native service. Each arm replays the published settings."""
    stocks = {port: HOST.copy() for port in PATH}
    if occupied:
        stocks[PATH[0]] = rank_one(tag_basis()[:, 0])
    rows, operators = [], []
    for a, b in zip(PATH, PATH[1:]):
        counts = swap_counts(stocks[a], stocks[b], rng, BOOKING_SHOTS)
        aa, bb, ab = counts
        raw = 2 * (aa + bb - 2 * ab) / BOOKING_SHOTS
        phi = float(np.clip(raw, 0, 2))
        ops = law.seam_kraus((a, b), np.sqrt(phi))
        for p in (a, b):
            stocks[p] = law.channel(ops, stocks[p])
        rows.append(
            {
                "seam": [a, b],
                "swap_yes_aa_bb_ab": counts,
                "raw_phi": raw,
                "booked_phi": phi,
            }
        )
        operators.append(ops)
    return rows, operators


def flight(operators, vector, arm, energy, dials=DIALS):
    """Follow native endpoint instruments, optional SWAP, then an optional received phase plate."""
    stocks = {port: HOST.copy() for port in PATH}
    stocks[PATH[0]] = rank_one(vector) if vector is not None else HOST.copy()
    frame = np.eye(3, dtype=complex)
    cuts = []
    for (a, b), ops in zip(zip(PATH, PATH[1:]), operators, strict=True):
        for p in (a, b):
            stocks[p] = law.channel(ops, stocks[p])
        frame = ops[0][:3, :3] @ frame
        if arm != "native":
            stocks[a], stocks[b] = stocks[b], stocks[a]
        if arm == "swap_phase":
            plate = frame @ np.diag(np.exp(-0.5j * dials / energy)) @ frame.conj().T
            rotated = plate @ stocks[b][:3, :3] @ plate.conj().T
            stocks[b] = np.pad(rotated, ((0, 3), (0, 3)))
        receiver = frame.conj().T @ stocks[b][:3, :3] @ frame
        cuts.append((stocks[PATH[0]][:3, :3].copy(), receiver))
    return cuts


def histogram(density, basis, rng):
    p = np.diag(basis.conj().T @ density @ basis).real
    if p.min() < -1.0e-10 or abs(p.sum() - 1.0) > 1.0e-10:
        raise ArithmeticError("Terminal tag probabilities fail normalization")
    p = np.maximum(0, p)
    return rng.multinomial(SHOTS, p / p.sum()).tolist()


def coherence_basis(j, quadrature):
    e = np.eye(3, dtype=complex)
    sign = 1 if quadrature == "x" else -1j
    return np.column_stack(
        (
            (e[:, 0] + sign * e[:, j]) / np.sqrt(2),
            (e[:, 0] - sign * e[:, j]) / np.sqrt(2),
            e[:, 3 - j],
        )
    )


def read_gaps(operators, arm, rng):
    """At L/E=1 infer relative phases from two independent received signed settings."""
    out = []
    for j in (1, 2):
        launch = (np.eye(3)[:, 0] + np.eye(3)[:, j]) / np.sqrt(2)
        density = flight(operators, launch, arm, 1)[0][1]
        counts = [histogram(density, coherence_basis(j, q), rng) for q in ("x", "y")]
        x, y = [(v[0] - v[1]) / SHOTS for v in counts]
        magnitude = np.hypot(x, y)
        radius = np.sqrt(2) * R_SIGNED
        phase = None
        interval = None
        if magnitude > radius:
            phase = 2 * np.arctan2(y, x)
            error = 2 * np.arcsin(radius / magnitude)
            interval = [float(phase - error), float(phase + error)]
        out.append(
            {
                "mode_pair": [0, j],
                "signed_counts_X_Y": counts,
                "visibility": magnitude,
                "visibility_upper": min(1.0, magnitude + radius),
                "splitting_fit": phase,
                "splitting_interval": interval,
            }
        )
    return out


def expected_tags(basis, source, length, energy, dials):
    phase = np.exp(-0.5j * np.array(dials) * length / energy)
    return np.abs(basis.conj().T @ (phase * basis[:, source])) ** 2


def blank_and_offset_checks(operators, data, keys, rng):
    """Read an anonymous source-off bank and compare two absolute offsets on the routed arm."""
    blank = {}
    shifted_error = 0.0
    max_blank = 0.0
    for conjugate in (False, True):
        basis = tag_basis().conj() if conjugate else tag_basis()
        for energy in ENERGY:
            for arm in ARMS:
                channel = f"{int(conjugate)}_{energy}_{arm}"
                controls = flight(operators, None, arm, energy)
                blank[channel] = [histogram(r, basis, rng) for _, r in controls]
            for lot, conj, source in keys:
                if conj != conjugate:
                    continue
                hist = next(row for row in data if row["lot"] == lot)["energy_runs"][
                    ENERGY.index(energy)
                ]
                for on, off in zip(
                    hist["receiver_counts_by_arm"]["native"],
                    blank[f"{int(conj)}_{energy}_native"],
                    strict=True,
                ):
                    max_blank = max(
                        max_blank, np.max(abs(np.subtract(on, off))) / SHOTS
                    )
                states = flight(operators, basis[:, source], "swap_phase", energy)
                shifted = flight(
                    operators, basis[:, source], "swap_phase", energy, DIALS + 4.0
                )
                for (_, rho), (_, alternative) in zip(states, shifted, strict=True):
                    shifted_error = max(
                        shifted_error, np.linalg.norm(rho - alternative, 2)
                    )
    if shifted_error > 2e-12:
        raise ArithmeticError(
            "A common phase unexpectedly changed a received density operator"
        )
    return blank, {
        "largest_native_source_on_off_difference": max_blank,
        "largest_source_on_off_difference_upper": max_blank + 2 * R_RATE,
        "mass_squared_offset": 4.0,
        "maximum_shifted_receiver_operator_difference": shifted_error,
    }


def map_tags(operators, keys, gaps, rng):
    data = []
    lab_max_native = lab_max_fit = lab_max_ratio = max_mixing = max_conjugate = 0.0
    fits = [0.0] + [v["splitting_fit"] for v in gaps["swap_phase"]]
    errors = [
        max(abs(a - v["splitting_fit"]) for a in v["splitting_interval"])
        for v in gaps["swap_phase"]
    ]
    for lot, conjugate, source in keys:
        basis = tag_basis().conj() if conjugate else tag_basis()
        record = {"lot": lot, "energy_runs": []}
        local = flight(operators, basis[:, source], "native", 1)[0][0]
        fixed = histogram(local, basis, rng)
        record["fixed_source_after_one_native_booking"] = fixed
        max_mixing = max(max_mixing, 1 - fixed[source] / SHOTS)
        ratio = {}
        for energy in ENERGY:
            readings = {}
            for arm in ARMS:
                cells = flight(operators, basis[:, source], arm, energy)
                counts = [histogram(r, basis, rng) for _, r in cells]
                readings[arm] = counts
                for length, h in enumerate(counts, 1):
                    rates = np.array(h) / SHOTS
                    if arm == "native":
                        lab_max_native = max(lab_max_native, np.max(abs(rates - 1 / 3)))
                    if arm == "swap_phase":
                        if length == energy:
                            ratio[energy] = rates
                        pred = expected_tags(basis, source, length, energy, fits)
                        # Only Ramsey counts train the fit, and the L/E=1 flavour banks are independent too.
                        err = np.max(abs(pred - rates))
                        if err > length / energy * max(errors) + R_RATE:
                            raise ArithmeticError(
                                "A held tag read falls outside the propagated allowance"
                            )
                        lab_max_fit = max(lab_max_fit, err)
            record["energy_runs"].append(
                {"energy_setting": energy, "receiver_counts_by_arm": readings}
            )
        lab_max_ratio = max(lab_max_ratio, np.max(abs(ratio[1] - ratio[2])))
        data.append(record)
    # Compare source-tag-matched conjugate frames at the far receiver, L=3 and E=1.
    for source in range(3):
        pair = [r for r, (_, _, tag) in zip(data, keys, strict=True) if tag == source]
        left, right = [
            np.array(r["energy_runs"][0]["receiver_counts_by_arm"]["swap_phase"][-1])
            for r in pair
        ]
        max_conjugate = max(max_conjugate, float(np.max(abs(left - right)) / SHOTS))
    return data, {
        "largest_native_deviation_from_uniform": lab_max_native,
        "largest_native_deviation_upper": lab_max_native + R_RATE,
        "largest_native_fixed_source_change": max_mixing,
        "largest_routed_tag_error_from_ramsey_only_fit": lab_max_fit,
        "largest_equal_L_over_E_tag_difference": lab_max_ratio,
        "largest_conjugate_tag_difference_at_3_over_1": max_conjugate,
    }


def run():
    # One pair of anonymously coded three-tag source banks, in conjugate analyzer frames.
    cases = [(conj, j) for conj in (False, True) for j in range(3)]
    key_rng = np.random.default_rng(SEED + 1)
    keys = [
        (f"T{i + 1:02}", *cases[n])
        for i, n in enumerate(key_rng.permutation(len(cases)))
    ]
    labs = []
    for seed, streams in zip(SEEDS, np.random.SeedSequence(SEED).spawn(2), strict=True):
        run_rng, blank_rng, terminal_rng = map(np.random.default_rng, streams.spawn(3))
        tape = clock(seed)
        rows, ops = bookings(run_rng, True)
        blank, _ = bookings(blank_rng, False)
        effort = []
        for length in (1, 2, 3):
            difference = sum(
                r["raw_phi"] - b["raw_phi"]
                for r, b in zip(rows[:length], blank[:length])
            )
            half = np.sqrt(48 * length * LOG_FACTOR / (2 * BOOKING_SHOTS))
            effort.append(
                {
                    "completed_bookings": length,
                    "source_minus_blank": difference,
                    "interval": [difference - half, difference + half],
                }
            )
        gaps = {arm: read_gaps(ops, arm, terminal_rng) for arm in ARMS}
        data, summary = map_tags(ops, keys, gaps, terminal_rng)
        source_off, extra = blank_and_offset_checks(ops, data, keys, terminal_rng)
        summary.update(extra)
        labs.append(
            {
                "clock_seed": seed,
                "public_opportunities": tape,
                "source_booking": rows,
                "blank_booking": blank,
                "effort": effort,
                "ramsey_at_first_receiver": gaps,
                "terminal_banks": data,
                "source_off_tag_counts_conjugate_energy_arm": source_off,
                "summary": summary,
            }
        )
    comparisons = 2 * (6 * 2 * 3 * 3 * 3 + 6 * 3 + 3 * 2 * 2 + 3 + 2 * 2 * 3 * 3 * 3)
    if comparisons > 2048:
        raise ArithmeticError("Confidence coverage family expanded")
    return {
        "schema": "oph.mv.neutral_flavour_transfer.v1",
        "seed": SEED,
        "path": PATH,
        "shots_per_terminal_setting": SHOTS,
        "shots_per_booking_setting": BOOKING_SHOTS,
        "energy_dials": ENERGY,
        "injected_mass_squared_offsets": DIALS.tolist(),
        "mixing_angles_rad_and_complex_phase": [0.56, 0.35, 0.66, 0.95],
        "tag_code_key_after_readout": [
            {"lot": lot, "conjugate_frame": bool(conj), "index": int(j)}
            for lot, conj, j in keys
        ],
        "statistical_family": {
            "coverage_at_least": 0.99,
            "registered_upper_number_of_bounds": 2048,
            "actual_number_of_bounds": comparisons,
            "per_probability_radius": R_RATE,
            "per_signed_mean_radius": R_SIGNED,
        },
        "labs": labs,
    }


def compact(obj):
    if isinstance(obj, (float, np.floating)):
        return round(float(obj), 10)
    if isinstance(obj, dict):
        return {k: compact(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [compact(v) for v in obj]
    return obj


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--write", action="store_true")
    modes.add_argument("--check", action="store_true")
    args = parser.parse_args()
    text = json.dumps(compact(run()), indent=2, allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(text)
    elif args.check:
        if RECEIPT.read_text() != text:
            raise SystemExit("Neutral readout differs from saved evidence.")
        print("Verified neutral flavour detector and booking records.")
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
