"""Decay, signed force and full-sign moving-phase tests on the same native output."""

import argparse
from functools import cache
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import betaincinv, betainccinv

from model.candidate_laws.mamenas_visser import candidate
from ...observer_metrology.charge import balance
from ..native_energy_transfer.__main__ import references
from . import source

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
TAIL = 0.01 / (2 * 16384)
PATHS, FORCE, PHASE = 2**18, 2**20, 2**21
SEEDS = (923401, 923419)
STOPS = (0, 1, 2, 4, 8, 16)


@cache
def cp(k, n):
    if not n:
        return [0.0, 1.0]
    lo = betaincinv(k, n - k + 1, TAIL) if k else 0.0
    hi = betainccinv(k + 1, n - k, TAIL) if k < n else 1.0
    return [float(lo), float(hi)]


def sub(a, b):
    return [a[0] - b[1], a[1] - b[0]]


def scale(a, c):
    return sorted([v * c for v in a])


def plus(a, b):
    return [a[0] + b[0], a[1] + b[1]]


def mean_bounds(counts, outcomes):
    # Simultaneous binomial bounds cover any observed modal bin. The
    # remainder of the law may occupy either extreme of the instrument.
    n = sum(counts)
    j = int(np.argmax(counts))
    error = cp(n - counts[j], n)[1]
    center = outcomes[j]
    return [
        center + error * (min(outcomes) - center),
        center + error * (max(outcomes) - center),
    ]


def force_bank(rho, b, polarity, offset, energy, admit, rng, standard):
    marks = source.material_momentum(rho, b, polarity, offset)
    rotor = np.rint(np.fft.fftfreq(41) * 41).astype(int)
    selected = rng.multinomial(FORCE, admit)
    n = FORCE - int(selected[0])
    if energy:
        law = sum(p * balance.clock_effect(int(k)) for k, p in zip(rotor, marks))
        bins = np.arange((abs(offset) + 3) ** 2 + 1)
        law = law[bins]
    else:
        bins = np.arange(offset - 3, offset + 4)
        law = marks[bins % 41]
    if abs(law.sum() - 1) > 1e-12:
        raise ArithmeticError("work read entered an uncalibrated bin")
    counts = rng.multinomial(n, np.maximum(law, 0) / np.maximum(law, 0).sum())
    origin = (
        {"commissioned_standard_starts": n}
        if standard
        else {
            "no_release_by_twelve": int(selected[0]),
            "first_release_times": selected[1:].tolist(),
        }
    )
    return {
        **origin,
        "outcomes": bins.tolist(),
        "counts": counts.tolist(),
        "mean_99": mean_bounds(counts, bins) if n else None,
    }


def assay(sector, arm, rng):
    rho, p, _, _ = source.emission(sector)
    modes, _ = references()[0][sector]
    std = arm == "opposite_standard"
    if std:
        v = references()[0][1 - sector][0][:, 1]
        rho = np.outer(v, v.conj())
    if arm == "vacuum_replacement":
        rho = np.outer(modes[:, 0], modes[:, 0].conj())
    # Unit standards bypass the donor. Conditional on emission the same
    # reduced material density reaches every force reader at every time.
    prob = 1.0 if std else p
    admit = np.r_[(1 - prob) ** 12, [prob * (1 - prob) ** j for j in range(12)]]
    raw = {}
    for pol in (-1, 1):
        raw[str(pol)] = {
            str(k): force_bank(rho, sector, pol, k, k != 0, admit, rng, std)
            for k in (-2, 0, 2)
        }
    pm = sub(raw["1"]["0"]["mean_99"], raw["-1"]["0"]["mean_99"])
    energy = plus(
        sub(raw["1"]["2"]["mean_99"], raw["1"]["-2"]["mean_99"]),
        sub(raw["-1"]["-2"]["mean_99"], raw["-1"]["2"]["mean_99"]),
    )
    return {
        "raw": raw,
        "momentum_raw": scale(pm, 0.5),
        "work_raw": scale(energy, 1 / 16),
    }


def phase_trials(rng):
    route = source.receiving_route()
    n = len(route)
    result = {}
    for word, contacts in source.words(route).items():
        matrix = source.sweep(n, contacts, word == "whole_exchange_control")
        u = np.ones(n) / math.sqrt(n)
        quotient = (np.eye(n) - np.outer(u, u)) @ matrix @ (np.eye(n) - np.outer(u, u))
        panels = {}
        for winding in (0, 1, n // 2):
            f = np.exp(2j * np.pi * winding * np.arange(n) / n) / math.sqrt(n)
            reading = []
            for t in STOPS:
                amp = np.vdot(f, np.linalg.matrix_power(matrix, t)[:, 0])
                row = {}
                for name, value in (("X", amp.real), ("Y", amp.imag)):
                    pr = 1 - 2.0**-12
                    # Index 0 is no emission. Remaining entries resolve both
                    # splitter signs and complete raw binary Ramsey outcomes.
                    probs = [1 - pr]
                    for sign in (1, -1):
                        probs.extend(
                            pr / 4 * (1 + sign * value * np.array([1.0, -1.0]))
                        )
                    counts = rng.multinomial(PHASE, np.maximum(probs, 0) / sum(probs))
                    total = PHASE - counts[0]
                    calibrated = int(counts[1] + counts[4])
                    lo, hi = cp(calibrated, int(total))
                    row[name] = {
                        "exact_contrast": float(value),
                        "no_release_plus_read_pair_minus_read_pair": counts.tolist(),
                        "conditional_contrast_99": [2 * lo - 1, 2 * hi - 1],
                    }
                reading.append(row)
            panels[str(winding)] = reading
        result[word] = {
            "physical_receiving_contacts": [[route[a], route[b]] for a, b in contacts],
            "nonconstant_largest_singular_value": float(np.linalg.norm(quotient, 2)),
            "mode_contrasts": panels,
        }
    return result


def summarize_decay(bank):
    first = bank["first_positive_output_time_zero_is_none"]
    terminal = bank["end_source_level_by_number_of_positive_receiver_reads"]
    survivors = np.cumsum(first[1:], dtype=int)
    bank["no_first_positive_output_by_offer_99"] = [
        cp(PATHS - int(k), PATHS) for k in survivors
    ]
    bank["terminal_hot_fraction_99"] = cp(sum(terminal[1]), PATHS)


def run():
    protocol = sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest()
    if protocol != "33224dee4fbb02a2b51b034b72919062da001193836fbab9be00ddab6f1299cb":
        raise ValueError("frozen local protocol changed")
    outs = {}
    for b in (0, 1):
        rho, p, gap, split = source.emission(b)
        e = references()[0][b][0][:, 1]
        outs[str(b)] = {
            "conditional_emitted_density_residual": float(
                np.linalg.norm(rho - np.outer(e, e.conj()))
            ),
            "per_booking_emission": p,
            "positive_gap": gap,
            "splitter_signed_path_residuals": split,
        }
    labs = {}
    for seed in SEEDS:
        rng = np.random.Generator(np.random.PCG64(seed))
        by_sector = {}
        for b in (0, 1):
            banks = {
                arm: source.path_bank(b, arm, rng, PATHS)
                for arm in ("registered", "cold", "ordinary", "reuse")
            }
            for bank in banks.values():
                summarize_decay(bank)
            # Independent, separately prepared hot donors demonstrate the
            # apparatus can represent two actually excited departing stocks.
            extra = source.path_bank(b, "registered", rng, PATHS)
            first = np.repeat(
                np.arange(13),
                banks["registered"]["first_positive_output_time_zero_is_none"],
            )
            second = np.repeat(
                np.arange(13), extra["first_positive_output_time_zero_is_none"]
            )
            rng.shuffle(second)
            double = np.bincount(
                (first > 0).astype(int) + (second > 0).astype(int), minlength=3
            )
            force = {
                arm: assay(b, arm, rng)
                for arm in ("emitted", "vacuum_replacement", "opposite_standard")
            }
            by_sector[str(b)] = {
                "open_and_controls": banks,
                "independent_two_hot_positive_outputs": double.tolist(),
                "mechanical": force,
            }
        for b in ("0", "1"):
            for arm in by_sector[b]["mechanical"].values():
                for meter in ("momentum", "work"):
                    unit = by_sector["0"]["mechanical"]["opposite_standard"][
                        meter + "_raw"
                    ]
                    ends = [v / q for v in arm[meter + "_raw"] for q in unit]
                    arm[meter + "_unit_99"] = [min(ends), max(ends)]
        labs[str(seed)] = {"sectors": by_sector, "phase": phase_trials(rng)}
    files = [
        HERE / "PROTOCOL.md",
        HERE / "__main__.py",
        HERE / "source.py",
        Path(candidate.__file__),
        HERE.parent / "native_energy_transfer/__main__.py",
        HERE.parent / "native_energy_transfer/results.json",
        HERE.parent / "coulomb_source/__main__.py",
        HERE.parent / "coulomb_source/results.json",
        Path(balance.__file__),
        HERE.parents[1] / "row_20/charge_transfer/__main__.py",
    ]
    return {
        "schema": "oph.mv.ow09.physical-decay.v1",
        "official_head": "88bc21747808ac6acca23d35e8f2c2372a4906e5",
        "inputs_sha256": {
            str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in files
        },
        "source": outs,
        "branch_reduction": source.branch_check(),
        "path_starts": PATHS,
        "charge_starts": FORCE,
        "phase_starts": PHASE,
        "receiving_route": source.receiving_route(),
        "phase_stops": STOPS,
        "phase_preparation_sector": 0,
        "labs": labs,
        "grade": "Partial",
        "full_submission_clearance": False,
    }


def stored(x):
    if isinstance(x, dict):
        return {k: stored(v) for k, v in x.items()}
    if isinstance(x, (tuple, list)):
        return [stored(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return round(float(x), 12) or 0.0
    if isinstance(x, np.integer):
        return int(x)
    return x


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    m = p.add_mutually_exclusive_group(required=True)
    m.add_argument("--write", action="store_true")
    m.add_argument("--check", action="store_true")
    args = p.parse_args()
    path = HERE / "results.json"
    data = json.dumps(stored(run()), indent=2, allow_nan=False) + "\n"
    if args.write:
        path.write_text(data)
    elif path.read_text() != data:
        raise SystemExit("decay or mass-premise receipt changed")
    else:
        print("Original decay, charge and phase records reproduced.")
