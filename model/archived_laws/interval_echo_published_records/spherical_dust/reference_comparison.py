"""Infer spherical source mass from two local singles and one shared reference match."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path

from model.candidate_laws.interval_echo import clock
from model.candidate_laws.interval_echo_partition_repair.published_strings import (
    archive,
)
from model.executable_model import federation
from model.experiments.interval_echo_clock.publication import SCHEDULE

from . import exterior_reader
from .body import gravitational_mass


RECEIPT = Path(__file__).with_suffix(".json")
SEEDS = range(2026112801, 2026112809)
TOLERANCE = Fraction(1, 10**8)


def compare(words, reference):
    """Census both stations' equality flags over the product address lottery."""
    flags = Counter(
        (t == ref_t, h == ref_h) for t, h in words for ref_t, ref_h in reference
    )
    return [flags[pair] for pair in archive.PAIRS]


def infer_coincidence(traveller, home, match, reference):
    counts = Counter(reference)
    q00, q01, q10, q11 = (
        Fraction(counts[pair], len(reference)) for pair in archive.PAIRS
    )
    contrast = q00 - q01 - q10 + q11
    if not contrast:
        raise ValueError(
            "The calibrated comparison is blind to coincidence at fixed singles"
        )
    return (match - q00 - (q10 - q00) * traveller - (q01 - q00) * home) / contrast


def minimum_lottery(words, traveller, home, minimum):
    """Reweight actual same-service words to attain the lower bound at both singles."""
    targets = dict(
        zip(
            archive.PAIRS,
            (
                1 - traveller - home + minimum,
                home - minimum,
                traveller - minimum,
                minimum,
            ),
            strict=True,
        )
    )
    counts = Counter(words)
    if any(p > 0 and counts[k] == 0 for k, p in targets.items()):
        raise ValueError(
            "A required lower-endpoint word is absent from the address archive"
        )
    weights = [targets[word] / counts[word] for word in words]
    if min(weights) < 0 or sum(weights) != 1:
        raise ValueError(
            "The lower-endpoint lottery must be a probability on registered addresses"
        )
    marginals = tuple(
        sum(w * pair[i] for w, pair in zip(weights, words, strict=True)) for i in (0, 1)
    )
    joint = sum(w * a * b for w, (a, b) in zip(weights, words, strict=True))
    if marginals != (traveller, home) or joint != minimum:
        raise ArithmeticError(
            "The realized endpoint changed a single rate or missed the coincidence bound"
        )
    return weights, marginals[0] + joint


def geometry_tickets(total_optical, total_massive):
    """Propagate the independently counted materials through the two exterior readers."""
    read = exterior_reader.survey(
        gravitational_mass(total_optical), gravitational_mass(total_massive)
    )
    return {
        "emission": read["emitted_inner_ticks"],
        "reception": read["received_outer_ticks"],
        "release_radius": [
            read["released_clocks"]["1"][s]["radius_ticks"] for s in ("1/16", "1/32")
        ],
    }


def mass_lengths(read):
    inner, outer = exterior_reader.INNER, exterior_reader.OUTER
    tick = Fraction(exterior_reader.TICK)
    emitted, received = read["emission"], read["reception"]
    ratio = Fraction(emitted[1] - emitted[0], received[1] - received[0])
    optical = (1 - ratio**2) / (Fraction(2, inner) - Fraction(2, outer) * ratio**2)
    a16, a32 = [
        2 * (r * tick - inner) * n**2
        for r, n in zip(read["release_radius"], (16, 32), strict=True)
    ]
    return (optical, -(inner**2) * (4 * a32 - a16) / 3)


def run():
    reference = archive.posted_words()
    counts = Counter(reference)
    if tuple(counts[p] for p in archive.PAIRS) != (12, 10, 3, 8):
        raise ValueError("The registered 33-word instrument has changed")
    ordinary, extra = exterior_reader.source_counts()["ordinary"]
    if ordinary <= 0 or extra:
        raise ValueError("The calibration requires a positive ordinary-only source")
    calibration = geometry_tickets(ordinary, ordinary)
    gains = [value / ordinary for value in mass_lengths(calibration)]
    carrier = federation(1)
    rows = []
    for seed in SEEDS:
        events = clock.material_replay(
            carrier, SCHEDULE, age_bits=3, analyzer=0, seed=seed
        )["local_events"]
        words = [(int(e["tick"]), int(e["home_tick"])) for e in events]
        if len(words) != sum(SCHEDULE) or any(
            pair != (e["oscillator_tick"], e["home_oscillator_tick"])
            or pair not in archive.PAIRS
            for pair, e in zip(words, events, strict=True)
        ):
            raise ValueError(f"The two native readers disagree on journey {seed}")
        t = Fraction(sum(a for a, _ in words), len(words))
        h = Fraction(sum(b for _, b in words), len(words))
        minimum = max(Fraction(0), t + h - 1)
        flags = compare(words, reference)
        c = infer_coincidence(t, h, Fraction(flags[3], sum(flags)), reference)
        fair = compare(words, archive.PAIRS)
        if Fraction(fair[3], sum(fair)) != Fraction(1, 4):
            raise ArithmeticError("The uniform reference control distinguishes sources")
        forecasts = {
            "coupled": [g * (t + c) for g in gains],
            "optically_blind": [gains[0] * t, gains[1] * (t + c)],
            "minimum_overlap": [g * (t + minimum) for g in gains],
        }
        # This input belongs to the material law. Neither held geometry nor
        # the material's direct coincidence census enters the predictions above.
        source_mass = Fraction(sum(a + a * b for a, b in words), len(words))
        endpoint_weights, endpoint_mass = minimum_lottery(words, t, h, minimum)
        if t + c != source_mass or not minimum <= c <= min(t, h):
            raise ArithmeticError(
                "The comparison disagrees with the independent source counts"
            )
        observations = {
            "coupled": geometry_tickets(source_mass, source_mass),
            "optically_blind": geometry_tickets(t, source_mass),
            "minimum_overlap": geometry_tickets(endpoint_mass, endpoint_mass),
        }
        for name, predicted in forecasts.items():
            measured = mass_lengths(observations[name])
            if (
                max(abs(p - m) for p, m in zip(predicted, measured, strict=True))
                >= TOLERANCE
            ):
                raise ArithmeticError(f"The {name} forecast fails on journey {seed}")
        blind = mass_lengths(observations["optically_blind"])
        if abs((blind[1] - blind[0]) - gains[1] * c) >= TOLERANCE:
            raise ArithmeticError(f"The split-coupling control fails on journey {seed}")
        rows.append(
            {
                "seed": seed,
                "source_words": ["".join(map(str, pair)) for pair in words],
                "agreement_flags_00_01_10_11": flags,
                "uniform_flags_00_01_10_11": fair,
                "ordinary": str(t),
                "home": str(h),
                "decoded_coincidence": str(c),
                "minimum_from_singles": str(minimum),
                "minimum_address_weights": list(map(str, endpoint_weights)),
                "predicted_mass_lengths": {
                    k: list(map(str, v)) for k, v in forecasts.items()
                },
                "readings": observations,
            }
        )
    return {
        "schema": "oph.spherical.reference-match.v1",
        "cells": carrier.cells,
        "age_bits": 3,
        "analyzer": 0,
        "schedule": list(SCHEDULE),
        "reference_words": ["".join(map(str, pair)) for pair in reference],
        "radii": [exterior_reader.INNER, exterior_reader.OUTER],
        "tick": str(Fraction(exterior_reader.TICK)),
        "ordinary_calibration_mass": str(ordinary),
        "ordinary_calibration_readings": calibration,
        "ordinary_gains": list(map(str, gains)),
        "tolerance_in_mass_length": str(TOLERANCE),
        "journeys": rows,
    }


def verify_replay(actual, saved):
    """Require the exact public source census and allow exterior last-tick roundoff."""

    def check_ticks(current, recorded):
        if set(current) != set(recorded):
            raise ValueError("The exterior instrument format changed")
        for channel, ticks in current.items():
            for new, old in zip(ticks, recorded[channel], strict=True):
                if type(old) is not int or abs(new - old) > 8:
                    raise ValueError(
                        f"Exterior {channel} tick differs from the recorded reading"
                    )

    dynamic = {"journeys", "ordinary_calibration_readings", "ordinary_gains"}
    if actual.keys() != saved.keys() or any(
        actual[k] != saved[k] for k in actual.keys() - dynamic
    ):
        raise ValueError("The source preparation or reference standard changed")
    calibration = saved["ordinary_calibration_readings"]
    check_ticks(actual["ordinary_calibration_readings"], calibration)
    gains = [
        value / Fraction(saved["ordinary_calibration_mass"])
        for value in mass_lengths(calibration)
    ]
    if list(map(str, gains)) != saved["ordinary_gains"]:
        raise ValueError("Stored gains disagree with their ordinary calibration")
    for fresh, row in zip(actual["journeys"], saved["journeys"], strict=True):
        geometry = {"readings", "predicted_mass_lengths"}
        if fresh.keys() != row.keys() or any(
            fresh[k] != row[k] for k in fresh.keys() - geometry
        ):
            raise ValueError(
                "The replay changed a native source word or comparison frequency"
            )
        t, c = Fraction(row["ordinary"]), Fraction(row["decoded_coincidence"])
        lowest = t + Fraction(row["minimum_from_singles"])
        arms = {
            "coupled": (t + c, t + c),
            "optically_blind": (t, t + c),
            "minimum_overlap": (lowest, lowest),
        }
        if (
            set(row["readings"]) != arms.keys()
            or set(row["predicted_mass_lengths"]) != arms.keys()
        ):
            raise ValueError("The set of exterior interventions changed")
        for name, masses in arms.items():
            read = row["readings"][name]
            check_ticks(fresh["readings"][name], read)
            predicted = [g * m for g, m in zip(gains, masses, strict=True)]
            if list(map(str, predicted)) != row["predicted_mass_lengths"][name]:
                raise ValueError(
                    "Stored forecast disagrees with its source and ordinary gains"
                )
            if any(
                abs(p - m) >= TOLERANCE
                for p, m in zip(predicted, mass_lengths(read), strict=True)
            ):
                raise ValueError("Stored geometry fails the source forecast")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        verify_replay(result, json.loads(RECEIPT.read_text()))
    print(
        f"Verified {len(result['journeys'])} complete native journeys and both exterior mass readings."
    )


if __name__ == "__main__":
    main()
