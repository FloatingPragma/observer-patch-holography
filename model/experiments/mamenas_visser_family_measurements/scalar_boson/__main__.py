"""Read scalar seam mismatches after an impulse and on a repeated native booking."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

from model.candidate_laws.mamenas_visser import candidate as mv
from model.experiments.mamenas_visser.__main__ import overlap_records, rank_one
from model.experiments.mamenas_visser.clock_bridge import phase_probe

HERE = Path(__file__).resolve().parent
CLOCK_FILE = HERE.parents[1] / "mamenas_visser/clock_records.json"
FILE = HERE / "results.json"
SEEDS = (295701, 295703)
SHOTS = 2**20
# The two labs form 418 intervals including the independent launch profiles.
EVENT_LIMIT = 512
ALPHA = 0.01 / EVENT_LIMIT
PATH = ((0, 1), (1, 8))
READOUTS = {"source": (0, 1), "near": (1, 7), "far": (8, 9)}
TIMES = (0, 1, 2, 5, 8, 11)
ISO = mv.SECTORS[0] / 3
X, Y, Z = np.eye(3)
SOURCES = {
    "isotropic_off": (ISO, ISO),
    "isotropic_pure": (ISO, rank_one(X)),
    "isotropic_sector": (ISO, mv.SECTORS[1] / 3),
    "aligned_off": (rank_one(X), rank_one(X)),
    "aligned_plus": (rank_one(X), rank_one((np.sqrt(2) * X + Y) / np.sqrt(3))),
    "aligned_minus": (rank_one(X), rank_one((np.sqrt(2) * X - Y) / np.sqrt(3))),
}


def swap(rng, a, b):
    return overlap_records(a, b, rng, SHOTS, alpha=ALPHA)


def mismatch_read(rng, a, b):
    bank = swap(rng, a, b)
    return {
        "plus_aa_bb_ab": [v["yes"] for v in bank["swap_records"].values()],
        "phi": bank["phi_estimate"],
        "interval": bank["phi_interval"],
    }


def tick_tape(clock):
    bits = clock["traveller_accepted_bits"]
    if sum(bits) != clock["public_reunion"]["traveller"]:
        raise ValueError("Clock reunion and accepted-bit tape disagree")
    stops = [i for i, bit in enumerate(bits, 1) if bit]
    if len(stops) < max(TIMES):
        raise ValueError("Insufficient accepted ticks")
    return {
        "interval_echo_seed": clock["interval_echo_seed"],
        "bits": bits,
        "opportunities_at_stops": {str(t): (stops[t - 1] if t else 0) for t in TIMES},
    }


def initial(case):
    background, pulse = SOURCES[case]
    return [pulse.copy()] + [background.copy() for _ in range(11)]


def advance(ports, edge, booked_phi, exchange):
    """Both endpoints receive their native channel, followed by the control's random swap."""
    a, b = edge
    ops = mv.seam_kraus(edge, np.sqrt(booked_phi))
    first, second = [mv.channel(ops, ports[p]) for p in edge]
    ports[a] = (1 - exchange) * first + exchange * second
    ports[b] = (1 - exchange) * second + exchange * first


def collect_path(rng, case, *, tape=None, exchange=0.0):
    ports = initial(case)
    records = []
    bookings = []
    for time in range(len(PATH) + 1):
        records.append(
            {
                name: mismatch_read(rng, ports[a], ports[b])
                for name, (a, b) in READOUTS.items()
            }
        )
        if time < len(PATH):
            edge = PATH[time]
            if tape is None:
                reading = mismatch_read(rng, ports[edge[0]], ports[edge[1]])
            else:
                reading = tape[time]
            advance(ports, edge, reading["phi"], exchange)
            bookings.append(reading)
    return {"bookings": bookings, "scalar_records": records}


def delta(left, right):
    low_a, high_a = left["interval"]
    low_b, high_b = right["interval"]
    return {
        "on_minus_off": left["phi"] - right["phi"],
        "interval": [low_a - high_b, high_a - low_b],
    }


def path_experiment(rng):
    arms = {
        key: collect_path(rng, key)
        for key in (
            "isotropic_off",
            "isotropic_pure",
            "isotropic_sector",
            "aligned_off",
            "aligned_plus",
        )
    }
    # These two coherent alternatives have identical overlap probabilities for both bookings.
    # Reusing the plus transcript is a coupling of their equal causal booking laws.
    tape = arms["aligned_plus"]["bookings"]
    arms["aligned_minus_coupled"] = collect_path(rng, "aligned_minus", tape=tape)
    arms["aligned_off_replayed"] = collect_path(rng, "aligned_off", tape=tape)
    iso_tape = arms["isotropic_pure"]["bookings"]
    arms["isotropic_pure_exchange"] = collect_path(
        rng, "isotropic_pure", tape=iso_tape, exchange=0.5
    )
    arms["isotropic_off_exchange"] = collect_path(
        rng, "isotropic_off", tape=iso_tape, exchange=0.5
    )
    contrasts = {}
    pairs = {
        "isotropic_native": ("isotropic_pure", "isotropic_off"),
        "isotropic_other_sector": ("isotropic_sector", "isotropic_off"),
        "aligned_adaptive": ("aligned_plus", "aligned_off"),
        "aligned_matched_tape": ("aligned_plus", "aligned_off_replayed"),
        "aligned_reversed_pulse": ("aligned_plus", "aligned_minus_coupled"),
        "isotropic_half_exchange": (
            "isotropic_pure_exchange",
            "isotropic_off_exchange",
        ),
    }
    for label, (on, off) in pairs.items():
        contrasts[label] = [
            {k: delta(a[k], b[k]) for k in READOUTS}
            for a, b in zip(
                arms[on]["scalar_records"], arms[off]["scalar_records"], strict=True
            )
        ]
    diag = rank_one((X + Y) / np.sqrt(2))
    source_tag = {}
    for case in ("aligned_plus", "aligned_minus"):
        hits = rng.binomial(SHOTS, mv.probability(SOURCES[case][1], diag))
        interval = binomtest(hits, SHOTS).proportion_ci(confidence_level=1 - ALPHA)
        source_tag[case] = {"diagonal_yes": int(hits), "interval": list(interval)}
    return {
        "arms": arms,
        "paired_contrasts": contrasts,
        "source_sign_detector": source_tag,
    }


def angle_interval(n, hits):
    """Inverse of 4 p(+) - 3 = cos(n g) on the first half cycle."""
    interval = binomtest(hits, SHOTS).proportion_ci(confidence_level=1 - ALPHA)
    return [float(np.arccos(np.clip(4 * p - 3, -1, 1)) / n) for p in reversed(interval)]


def cosine_range(n, interval):
    lo, hi = (n * x for x in interval)
    extremal = (
        np.arange(int(np.ceil(lo / np.pi)), int(np.floor(hi / np.pi)) + 1) * np.pi
    )
    values = 1 - np.cos(np.r_[lo, hi, extremal])
    return [float(min(values)), float(max(values))]


def infer(records):
    one, two = (angle_interval(t, records[str(t)]["plus_aa_bb_ab"][2]) for t in (1, 2))
    if one[1] >= np.pi / 2:
        raise ValueError("One-tick bank does not select the two-tick cosine branch")
    interval = [max(one[0], two[0]), min(one[1], two[1])]
    if interval[0] > interval[1]:
        return {"compatible": False, "one_tick": one, "two_ticks": two}
    probability = records["2"]["plus_aa_bb_ab"][2] / SHOTS
    frequency = np.arccos(np.clip(4 * probability - 3, -1, 1)) / 2
    held = {}
    for t in TIMES[3:]:
        predicted = cosine_range(t, interval)
        measured = records[str(t)]["interval"]
        held[str(t)] = {
            "forecast": predicted,
            "observed": measured,
            "overlap": max(measured[0], predicted[0]) <= min(measured[1], predicted[1]),
        }
    return {
        "compatible": True,
        "frequency": float(frequency),
        "interval": interval,
        "held": held,
    }


def spectral_experiment(rng):
    # The booking stock is pure against P0/3. Its measured contrast sets all subsequent turns.
    booking = mismatch_read(rng, rank_one(X), ISO)
    phi = booking["phi"]
    generator, _, _, gap = phase_probe(PATH[0], np.sqrt(phi))
    _, modes = np.linalg.eigh(generator[:3, :3])
    low, centre, high = modes.T
    readouts = {}
    lots = {
        "stationary": high,
        "axial_circular": (centre + high) / np.sqrt(2),
        "opposite_circular": (low + high) / np.sqrt(2),
    }
    terminal_sources = {}
    for name, axis in lots.items():
        source = rank_one(axis)
        witness = source.copy()
        ops = mv.seam_kraus(PATH[0], np.sqrt(phi))
        records = {}
        for t in range(max(TIMES) + 1):
            if t in TIMES:
                records[str(t)] = mismatch_read(rng, source, witness)
            if t < max(TIMES):
                source = mv.channel(ops, source)
        readouts[name] = {"records": records}
        terminal_sources[name] = source
        if name != "stationary":
            readouts[name]["short_time_fit"] = infer(records)
    # Fresh copies measure every one of the thirty seams at launch.
    for name, axis in lots.items():
        ports = [ISO.copy() for _ in range(12)]
        ports[0] = ports[5] = rank_one(axis)
        readouts[name]["launch_profile_in_cell_seam_order"] = [
            mismatch_read(rng, ports[a], ports[b]) for a, b in mv.LABELLING
        ]
        readouts[name]["last_serviced_seam"] = mismatch_read(
            rng, terminal_sources[name], ISO
        )
    return {
        "booked_setting": booking,
        "adjacent_eigenphase_gap": gap,
        "readouts": readouts,
    }


def run():
    clock_stocks = json.loads(CLOCK_FILE.read_text())["specimens"]
    labs = []
    for seed, clock in zip(SEEDS, clock_stocks, strict=True):
        rng = np.random.default_rng(seed)
        labs.append(
            {
                "seed": seed,
                "clock": tick_tape(clock),
                "path": path_experiment(rng),
                "spectroscopy": spectral_experiment(rng),
            }
        )
    return {
        "schema": "oph.mv.scalar_mismatch_impulse.v1",
        "shots_per_bank": SHOTS,
        "elementary_interval_limit": EVENT_LIMIT,
        "family_coverage_at_least": 0.99,
        "path": PATH,
        "detector_edges": READOUTS,
        "cell_seams": mv.LABELLING,
        "labs": labs,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()
    text = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.write:
        FILE.write_text(text)
    elif args.check:
        if FILE.read_text() != text:
            raise SystemExit("Scalar impulse or spectral replay differs")
        print("Scalar impulse and spectral records match.")
    else:
        print(text, end="")
