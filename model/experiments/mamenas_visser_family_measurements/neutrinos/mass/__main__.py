"""Absolute mass from the travel of an axial density fringe on the clocked Mamenas–Visser chart."""

import argparse
import json
import re
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import binomtest

from model.candidate_laws.interval_echo.clock import material_replay
from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import federation
from model.experiments.interval_echo_clock.publication import SCHEDULE
from model.experiments.mamenas_visser import defect_field as field
from model.experiments.mamenas_visser.clock_bridge import phase_probe, projector, SEEDS
from model.experiments.mamenas_visser.__main__ import overlap_records
from model.experiments.mamenas_visser_family_measurements.charged_leptons.__main__ import (
    coin_at,
)
from model.experiments.mamenas_visser_family_measurements.neutrinos.__main__ import (
    DIALS,
    tag_basis,
    expected_tags,
)
from model.experiments.mamenas_visser_family_measurements.neutrinos.mass import (
    calibration as physical,
)

SEED = 690331
N = 512
A = 1 / 32
DT = A
TICKS = 64
PAIRS = ((1, 2), (3, 4), (5, 7))
OFFSETS = (0.25, 1.25)
PLANTS = [float(m) for base in OFFSETS for m in base + DIALS]
CODES = ("P5", "P1", "P6", "P4", "P3", "P2")
NULL = "N"
SHOTS = 1 << 27
CAL_SHOTS = 1 << 29
ALPHA = 0.01
MAX_BOUNDS = 1024
EPS = np.sqrt(2 * np.log(2 * MAX_BOUNDS / ALPHA) / SHOTS)
MASS_DOMAIN = (0.0, 4.0)
POSITIONS = np.arange(N)
SPIN = np.kron(np.array([[1.0], [1.0]]) / np.sqrt(2), np.eye(2))
RECEIPT = Path(__file__).with_name("results.json")


def controls():
    phis = {NULL: 0.0}
    for code, m2 in zip(CODES, PLANTS, strict=True):
        s = brentq(
            lambda x: phase_probe(field.EDGE, x)[3] - np.sqrt(m2) * DT,
            *law.CONTRAST_RANGE,
        )
        phis[code] = s * s
    return phis


def decoded_booking(label, menu, rng):
    """Resolve a promised comparison stock selected from the finite contrast menu."""
    phi = menu[label]
    a, b = np.eye(6)[:2]
    helper = np.sqrt(1 - phi / 2) * a + np.sqrt(phi / 2) * b
    bank = overlap_records(projector(a), projector(helper), rng, CAL_SHOTS)
    counts = [bank["swap_records"][k]["yes"] for k in ("aa", "bb", "ab")]
    if counts[0] != CAL_SHOTS or counts[1] != CAL_SHOTS:
        raise ArithmeticError(
            "The enrolled pure comparison stocks failed their purities"
        )
    interval = binomtest(CAL_SHOTS - counts[-1], CAL_SHOTS).proportion_ci(
        confidence_level=1 - ALPHA / MAX_BOUNDS
    )
    ci = [4 * interval.low, 4 * interval.high]
    matches = [k for k, v in menu.items() if ci[0] <= v <= ci[1]]
    if len(matches) != 1:
        raise ArithmeticError("Booking stock fails the unique menu calibration")
    return {
        "plus_counts_aa_bb_ab": counts,
        "raw_phi": bank["raw_phi"],
        "stock_phi_interval": ci,
        "decoded_code": matches[0],
        "published_phi": menu[matches[0]],
    }


def clock_tape(seed):
    events = material_replay(federation(0), 6 * SCHEDULE, seed=seed)
    bits = [int(b["tick"]) for b in events["local_events"]]
    if sum(bits) != events["reunion"]["traveller"]:
        raise ArithmeticError("Reunion and traveller counts differ")
    stop = int(np.flatnonzero(bits)[TICKS - 1]) + 1
    return bits[:stop]


def momentum_meter(rng):
    labels = [1, 2, 3, 4, 5, 7]
    translation = 8
    out = {}
    for n in labels:
        wave = np.exp(2j * np.pi * n * POSITIONS / N) / np.sqrt(N)
        overlap = np.vdot(wave, np.roll(wave, -translation))
        cx, cy = [
            int(rng.binomial(SHOTS, (1 + q) / 2)) for q in (overlap.real, overlap.imag)
        ]
        z = (2 * cx / SHOTS - 1) + 1j * (2 * cy / SHOTS - 1)
        angle = np.angle(z)
        radius = np.arcsin(np.sqrt(2) * EPS / abs(z))
        lo, hi = (
            N * np.array([angle - radius, angle + radius]) / (2 * np.pi * translation)
        )
        if int(np.ceil(lo)) != int(np.floor(hi)):
            raise ArithmeticError(
                "The momentum receiver cannot uniquely read the promised integer"
            )
        out[str(n)] = {
            "X_Y_plus": [cx, cy],
            "principal_winding_interval": [lo, hi],
            "winding": int(np.ceil(lo)),
        }
    return out


def select_mode(n, coin):
    def step(routed):
        forward = field.fourier_step(N, (n, 0, 0), coin, routed=routed)
        reverse = field.fourier_step(
            N, (n, 0, 0), coin, routed=routed, reverse_order=True
        )
        return reverse @ forward

    motion = step(True)
    values, vectors = np.linalg.eig(SPIN.conj().T @ motion @ SPIN)
    index = np.argmin(np.angle(values))
    mode = SPIN @ vectors[:, index]
    if (
        np.angle(values[index]) >= 0
        or np.linalg.norm(motion @ mode - values[index] * mode) > 1e-12
    ):
        raise ArithmeticError("The positive-frequency source filter failed")
    mode = mode * np.exp(-1j * np.angle(mode[np.argmax(abs(mode))]))
    return mode / np.linalg.norm(mode), motion, step(False)


def position_densities(pair, coin, routed, ticks=TICKS):
    sources, terminals = [], []
    for n in pair:
        mode, motion, onsite = select_mode(n, coin)
        wave = np.exp(2j * np.pi * n * POSITIONS / N)[:, None] / np.sqrt(2 * N)
        sources.append(wave * mode)
        terminals.append(
            wave
            * (np.linalg.matrix_power(motion if routed else onsite, ticks // 2) @ mode)
        )
    p = [np.sum(abs(sum(block)) ** 2, axis=1) for block in (sources, terminals)]
    if any(abs(row.sum() - 1.0) > 2e-12 for row in p):
        raise ArithmeticError("The position measurements lost outcomes")
    return [row / row.sum() for row in p]


def generate_banks(phi, pairs, rng, routed=True):
    coin, _ = coin_at(np.sqrt(phi), 0)
    banks = []
    for pair in pairs:
        probabilities = position_densities(pair, coin, routed)
        hist = [rng.multinomial(SHOTS, p).tolist() for p in probabilities]
        banks.append({"windings": list(pair), "position_at_release_and_cut": hist})
    return banks


def shifts(row):
    low, high = row["windings"]
    weight = np.exp(2j * np.pi * (high - low) * POSITIONS / N)
    phases = []
    errors = []
    for counts in row["position_at_release_and_cut"]:
        z = np.dot(counts, weight) / sum(counts)
        if abs(z) <= np.sqrt(2) * EPS:
            raise ArithmeticError("The density fringe has unresolved phase")
        phases.append(z / abs(z))
        errors.append(np.arcsin(np.sqrt(2) * EPS / abs(z)))
    shift = float(np.angle(phases[1] * np.conj(phases[0])))
    return np.array([shift, shift - sum(errors), shift + sum(errors)])


def speed_ratio(mass, pair):
    angles = 4 * np.pi * np.array(pair) / N
    eigenphases = np.arccos(np.clip(np.cos(2 * DT * mass) * np.cos(angles), -1, 1))
    return float(np.diff(eigenphases)[0] / np.diff(angles)[0])


def invert(speed, pair):
    # Calibrated principal band, with its zero-mass endpoint retained.
    if speed >= speed_ratio(0.0, pair):
        return 0.0
    if speed <= speed_ratio(MASS_DOMAIN[1], pair):
        return MASS_DOMAIN[1]
    return brentq(lambda mass: speed_ratio(mass, pair) - speed, *MASS_DOMAIN)


def ratio_interval(row, reference):
    obs, lo, hi = shifts(row)
    null, nlo, nhi = shifts(reference)
    if nlo <= 0:
        raise ArithmeticError("The null reference has no resolved displacement")
    candidates = [a / b for a in (lo, hi) for b in (nlo, nhi)]
    return [obs / null, min(candidates), max(candidates)]


def fit(banks, null_banks, *, native=False):
    rows = []
    for row, reference in zip(banks, null_banks, strict=True):
        point, lo, hi = ratio_interval(row, reference)
        pair = row["windings"]
        out = {
            "winding_pair": pair,
            "speed_over_null": point,
            "speed_interval": [lo, hi],
        }
        if not native:
            if hi < speed_ratio(MASS_DOMAIN[1], pair) or lo > speed_ratio(0.0, pair):
                raise ArithmeticError(
                    "The accepted band excludes every allowed rest scale"
                )
            out["mass_estimate"] = invert(point, pair)
            out["mass_interval"] = [invert(hi, pair), invert(lo, pair)]
        rows.append(out)
    if native:
        return {"measurements": rows}
    # This reader has no access to the source menu or its eigenphases.
    train = rows[:2]
    lo = max(r["mass_interval"][0] for r in train)
    hi = min(r["mass_interval"][1] for r in train)
    if lo > hi:
        raise ArithmeticError("The two measured momenta cannot share a rest scale")
    # A simple mean of the two separately inferred masses lies inside the joint interval after projection.
    estimate = float(np.clip(np.mean([r["mass_estimate"] for r in train]), lo, hi))
    held = rows[-1]
    prediction = [
        speed_ratio(hi, held["winding_pair"]),
        speed_ratio(lo, held["winding_pair"]),
    ]
    held_lo, held_hi = held["speed_interval"]
    if prediction[1] < held_lo or held_hi < prediction[0]:
        raise ArithmeticError(
            "The held momentum disagrees with the inferred rest scale"
        )
    return {
        "measurements": rows,
        "fit_from_first_two": estimate,
        "joint_mass_interval": [lo, hi],
        "held_speed_prediction": speed_ratio(estimate, held["winding_pair"]),
        "held_prediction_interval": prediction,
    }


def source_tags(rng):
    basis = tag_basis()
    return {
        basis_name: [
            rng.multinomial(SHOTS, abs(U[:, s]) ** 2).tolist() for s in range(3)
        ]
        for basis_name, U in (("ABC", basis), ("conjugates", basis.conj()))
    }


def gauge_visibility(menu):
    """Compare three possible uninstrumented multiplets behind the same guide."""
    up = np.array([1.0, 0.0])
    colour = np.array([1.0, 1.0j, -1.0]) / np.sqrt(3)
    spectators = {
        "singlet": np.ones(1),
        "colourless_weak_doublet": up,
        "colour_triplet_weak_doublet": np.kron(colour, up),
    }
    maxima = dict.fromkeys(spectators, 0.0)
    pair = PAIRS[-1]
    for code in CODES:
        coin, _ = coin_at(np.sqrt(menu[code]), 0)
        reference = position_densities(pair, coin, True)[1]
        for name, spectator in spectators.items():
            branches = []
            for n in pair:
                source, period, _ = select_mode(n, coin)
                unitary = np.kron(period, np.eye(len(spectator)))
                terminal = np.linalg.matrix_power(unitary, TICKS // 2) @ np.kron(
                    source, spectator
                )
                wave = np.exp(2j * np.pi * n * POSITIONS / N) / np.sqrt(2 * N)
                branches.append(wave[:, None] * terminal)
            marginal = np.sum(abs(sum(branches)) ** 2, axis=1)
            maxima[name] = max(maxima[name], float(np.max(abs(marginal - reference))))
    return {
        "held_position_probability_max_change": maxima,
        "scope": "spectator extensions with identity interaction and gauge-blind records, all six guides on the held pair",
        "charged_partner_names_equally_compatible": 6,
        "charged_current_daughter_record": False,
        "gauge_charge_response_record": False,
    }


def compare_readers(fits, bookings):
    """Use the source key only after the position-only estimator has returned."""
    inferred = {code: fit["fit_from_first_two"] ** 2 for code, fit in fits.items()}
    intervals = {
        code: np.square(fit["joint_mass_interval"]) for code, fit in fits.items()
    }

    def difference(upper, lower):
        return {
            "estimate": inferred[upper] - inferred[lower],
            "interval": [
                intervals[upper][0] - intervals[lower][1],
                intervals[upper][1] - intervals[lower][0],
            ],
        }

    shifts_by_mode = [difference(CODES[i + 3], CODES[i]) for i in range(3)]
    joint = [
        max(d["interval"][0] for d in shifts_by_mode),
        min(d["interval"][1] for d in shifts_by_mode),
    ]
    if joint[0] > joint[1]:
        raise ArithmeticError("The paired spectra exclude a shared offset")
    spectrum_gaps = {}
    for name, indices in (("low", CODES[:3]), ("shifted", CODES[3:])):
        spectrum_gaps[name] = [difference(indices[j], indices[0]) for j in (1, 2)]
    # Independent forecast from raw stock counts, without classifying the stock against the menu.
    v, w = law.port_vectors()[0][list(field.EDGE)]
    linear = np.linalg.norm(v + w) ** 2 / 16
    quadratic = np.linalg.norm(np.cross(v, w)) ** 2 / 64

    def mass_from_phi(phi):
        return law.THETA * np.sqrt(linear * phi + quadratic * phi**2) / DT

    effort = {}
    for code in CODES:
        phi = bookings[code]["raw_phi"]
        effort[code] = {
            "bookings_per_station": TICKS,
            "per_station_sum_of_published_phi": TICKS * bookings[code]["published_phi"],
            "predicted_mass_from_raw_swap_counts": mass_from_phi(phi),
            "prediction_interval": [
                mass_from_phi(x) for x in bookings[code]["stock_phi_interval"]
            ],
        }
    return {
        "squared_splittings": spectrum_gaps,
        "offset_by_propagation_mode": shifts_by_mode,
        "common_squared_offset_interval": joint,
        "repair_forecasts": effort,
        "seam_coefficients_linear_and_quadratic": [linear, quadratic],
    }


def run():
    menu = controls()
    labs = []
    for seed, seed_seq in zip(
        SEEDS, np.random.SeedSequence(SEED).spawn(2), strict=True
    ):
        cal_rng, mom_rng, detect_rng, tag_rng = map(
            np.random.default_rng, seed_seq.spawn(4)
        )
        calibration = {
            code: decoded_booking(code, menu, cal_rng)
            for code in (NULL, *sorted(CODES))
        }
        equipment = momentum_meter(mom_rng)
        pairs = [tuple(equipment[str(n)]["winding"] for n in pair) for pair in PAIRS]
        tape = clock_tape(seed)
        reference = generate_banks(
            calibration[NULL]["published_phi"], pairs, detect_rng
        )
        speeds = []
        for pair, reference_bank in zip(pairs, reference, strict=True):
            q = 2 * np.pi * (pair[1] - pair[0]) / (N * A)
            speeds.append((shifts(reference_bank) / (q * sum(tape) * DT)).tolist())
        fits, banks = {}, {}
        for code in sorted(CODES):
            banks[code] = generate_banks(
                calibration[code]["published_phi"], pairs, detect_rng
            )
            fits[code] = fit(banks[code], reference)
        native = generate_banks(
            calibration[CODES[0]]["published_phi"], pairs, detect_rng, False
        )
        tag_counts = source_tags(tag_rng)
        labs.append(
            {
                "seed": seed,
                "accepted_clock": tape,
                "bookings": calibration,
                "momenta": equipment,
                "source_tag_to_guide_counts": tag_counts,
                "null_banks": reference,
                "null_speeds_point_low_high": speeds,
                "flight_banks": banks,
                "fits": fits,
                "native_only_banks": native,
                "native_only": fit(native, reference, native=True),
                "after_unblinding": compare_readers(fits, calibration),
            }
        )
    # The earlier phase-only experiment at identical L/E cannot distinguish the two spectra.
    offset_error = max(
        abs(
            expected_tags(U, i, L, E, DIALS + OFFSETS[0])
            - expected_tags(U, i, L, E, DIALS + OFFSETS[1])
        ).max()
        for U in (tag_basis(), tag_basis().conj())
        for i in range(3)
        for L in (1, 2, 3)
        for E in (1, 2)
    )
    # Per lab: seven pure-stock binomial intervals, twelve signed winding means,
    # and eight arms x three momentum pairs x two times x two signed position moments.
    bounds = 2 * (7 + 12 + 8 * 3 * 2 * 2)
    if bounds > MAX_BOUNDS:
        raise ArithmeticError("Confidence family grew beyond its allowance")
    return {
        "schema": "oph.mv.neutrino_absolute_fringe_mass.v1",
        "seed": SEED,
        "chart": {
            "sites": N,
            "spacing": A,
            "duration_per_accepted_tick": DT,
            "ticks": TICKS,
            "spatial_pairs_train_train_hold": PAIRS,
            "principal_mass_domain": MASS_DOMAIN,
        },
        "eligibility": "positive-frequency branch, supplied X-spin, neutral internal tag and coherent routed guides",
        "shots_per_bank": SHOTS,
        "calibration_shots": CAL_SHOTS,
        "simultaneous_confidence": 1 - ALPHA,
        "number_of_primary_bounds": bounds,
        "primary_cap": MAX_BOUNDS,
        "source_key_opened_after_dispersion_fit": {
            c: {
                "spectrum": "low" if i < 3 else "shifted",
                "mode": i % 3,
                "supplied_mass_squared": PLANTS[i],
            }
            for i, c in enumerate(CODES)
        },
        "phase_only_offset_max_discrepancy": offset_error,
        "mass_units": "hbar=1, one spatial unit per null-travel clock unit",
        "physical_comparison": physical.compare(labs, CODES),
        "flavour_and_gauge_identifiability": gauge_visibility(menu),
        "labs": labs,
    }


def compact(obj):
    if isinstance(obj, (float, np.floating)):
        return round(float(obj), 12)
    if isinstance(obj, dict):
        return {k: compact(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [compact(v) for v in obj]
    return obj


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--write", action="store_true")
    group.add_argument("--check", action="store_true")
    args = ap.parse_args()
    raw = json.dumps(compact(run()), indent=2, allow_nan=False)
    packed = (
        re.sub(
            r"\[\s*([-.\dEe+]+(?:,\s*[-.\dEe+]+)*)\s*\]",
            lambda m: "[" + re.sub(r",\s*", ", ", m.group(1)) + "]",
            raw,
        )
        + "\n"
    )
    if args.write:
        RECEIPT.write_text(packed)
    elif packed != RECEIPT.read_text():
        raise SystemExit("Mass-flight receipt differs")
    else:
        print("Absolute mass flight receipt reproduced.")


if __name__ == "__main__":
    main()
