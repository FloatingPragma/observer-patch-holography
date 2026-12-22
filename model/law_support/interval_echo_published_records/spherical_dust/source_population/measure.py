"""Acquire native source words and send their complete forecast through the sphere."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import log, sqrt
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.interval_echo import clock
from model.executable_model import federation
from model.experiments.interval_echo_clock.publication import SCHEDULE
from .. import exterior_reader, reference_comparison as sphere
from . import law

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json"
RUNS = 96
ALPHA_PER_TEST = 0.01 / 12


def bound(n, alpha=ALPHA_PER_TEST):
    return sqrt(log(2 / alpha) / (2 * n))


def resolving_columns(angle, expected):
    """Calibrate the two possible prepared rails against the entire native operator."""
    h0, h1 = clock.law.local_term_parts()
    columns = [clock.law.SRC.index(pair) for pair in ((2, 0), (0, 2))]
    resolved = expm(-1j * angle * (h0 + clock.KAPPA * h1))[:, columns]
    outside = np.delete(resolved, columns, axis=0)
    if np.linalg.norm(outside) > 1e-11:
        raise ArithmeticError("A resolving pulse left the occupied double rails")
    rates = {
        2: float(abs(resolved[columns[1], 0]) ** 2),
        0: float(abs(resolved[columns[1], 1]) ** 2),
    }
    if max(abs(rates[2] - expected), abs(rates[0] - (1 - expected))) > 1e-11:
        raise ArithmeticError(
            "The native transition columns disagree with the dimer reduction"
        )
    return rates


def raw_journeys(level, rates=None):
    carrier = federation(level)

    # Use the same native clock implementation for both laws. Only the two
    # Born columns used to resolve a coin change in the control.
    class ChangedClock(clock.Registers):
        def __init__(self, car, seed):
            super().__init__(car, seed)
            self.rates = rates.copy()

    shots = []
    for run in range(RUNS):
        seed = 19040000 + 1000 * level + run
        if rates is None:
            saved = clock.material_replay(carrier, SCHEDULE, seed=seed, age_bits=3)
        else:
            with patch.object(clock, "Registers", ChangedClock):
                saved = clock.material_replay(carrier, SCHEDULE, seed=seed, age_bits=3)
        events = saved["local_events"]
        if len(events) != sum(SCHEDULE):
            raise ArithmeticError("A scheduled clock appointment is missing")
        words = {}
        for field, hand, oscillator in (
            ("traveller", "tick", "oscillator_tick"),
            ("home", "home_tick", "home_oscillator_tick"),
        ):
            bits = [e[hand] for e in events]
            if (
                bits != [e[oscillator] for e in events]
                or sum(bits) != saved["reunion"][field]
            ):
                raise ArithmeticError("The mechanical and coherent hands disagree")
            words[field] = "".join(str(x) for x in bits)
        shots.append(dict(seed=seed, **words))
    return shots


def count_panel(shots, total_law, native):
    mass = Counter()
    ordinary = coincidence = flips = 0
    for row in shots:
        t, h = row["traveller"], row["home"]
        n = t.count("1")
        c = sum(a == b == "1" for a, b in zip(t, h, strict=True))
        flips += sum(a != b for a, b in zip("0" + h[:-1], h, strict=True))
        mass[n + c] += 1
        ordinary += n
        coincidence += c
    transitions = len(shots) * sum(SCHEDULE)
    flip_target = 0.5 if native else 0.25
    if abs(flips / transitions - flip_target) > bound(transitions):
        raise ArithmeticError(
            "The home flip frequency misses its transition-law interval"
        )
    result = {
        "ordinary": ordinary,
        "coincidences": coincidence,
        "home_flips": flips,
        "home_services": transitions,
        "flip_frequency": flips / transitions,
        "flip_radius": bound(transitions),
    }
    if native:
        maximum = 0.0
        seen = 0
        predicted = Q(0)
        for key in sorted(total_law.keys() | mass.keys()):
            predicted += total_law.get(key, 0)
            seen += mass[key]
            maximum = max(maximum, abs(seen / len(shots) - float(predicted)))
        if maximum > bound(len(shots)) or abs(coincidence / ordinary - 0.5) > bound(
            ordinary
        ):
            raise ArithmeticError(
                "The unconditioned source forecast misses the sampled tapes"
            )
        result.update(
            cdf_distance=maximum,
            cdf_radius=bound(len(shots)),
            coincidence_per_ordinary=coincidence / ordinary,
            conditional_radius=bound(ordinary),
        )
    return result


def apertures():
    exact = law.aperture_check()
    left = [Q(2), Q(1, 3), Q(0), Q(1)]
    right = [Q(0), Q(3, 4), Q(5), Q(1, 2)]
    means = [sum(left) / 2, sum(right) / 2]
    scores = {}
    for data in product((0, 1), repeat=4):
        left_read, right_read = [
            sum(w * b for w, b in zip(weights, data, strict=True))
            for weights in (left, right)
        ]
        scores["".join(map(str, data))] = (left_read - means[0]) * (right_read - means[1])
    gate = clock.Registers(federation(0), seed=19048000)
    gate.prepare_front(0)
    groups = 32768
    counts = Counter(
        "".join(str(gate.fair(0, {0})) for _ in range(4)) for _ in range(groups)
    )
    measured = sum(counts[k] * s for k, s in scores.items()) / groups
    halfwidth = float(max(scores.values()) - min(scores.values())) * bound(groups, 0.01)
    if abs(float(measured - Q(exact["covariance"]))) > halfwidth:
        raise ArithmeticError(
            "The independent weighted-aperture read misses the covariance"
        )
    return dict(
        exact=exact,
        groups=groups,
        seed=19048000,
        counts=dict(sorted(counts.items())),
        centered_mean=str(measured),
        halfwidth=halfwidth,
    )


def exterior(joint, total):
    ordinary, collar = exterior_reader.source_counts()["ordinary"]
    if ordinary <= 0 or collar != 0:
        raise ValueError("A positive ordinary-only reference is required")
    calibration = sphere.geometry_tickets(ordinary, ordinary)
    gains = [m / ordinary for m in sphere.mass_lengths(calibration)]
    records = []
    holding = sum(SCHEDULE)
    maximum = [Q(0), Q(0)]
    for count, chance in total.items():
        stock = Q(count, holding)
        read = sphere.geometry_tickets(stock, stock)
        measured = sphere.mass_lengths(read)
        for i, gain in enumerate(gains):
            maximum[i] = max(maximum[i], abs(measured[i] - gain * stock))
        records.append({"count": count, "probability": str(chance), "read": read})
    if max(maximum) > sphere.TOLERANCE:
        raise ArithmeticError(
            "A supported count misses the ordinary-calibrated exterior forecast"
        )
    n, c = max(sorted(joint), key=joint.get)
    split = sphere.geometry_tickets(Q(n, holding), Q(n + c, holding))
    for actual, mass, gain in zip(
        sphere.mass_lengths(split), (n, n + c), gains, strict=True
    ):
        if abs(actual - gain * mass / holding) > sphere.TOLERANCE:
            raise ArithmeticError("The counted source misses the blind optical control")
    return {
        "calibration": calibration,
        "ordinary_mass": str(ordinary),
        "gains": list(map(str, gains)),
        "records": records,
        "max_errors": list(map(float, maximum)),
        "blind": {"ordinary": n, "coincidence": c, "read": split},
    }


def run():
    rates = law.traveller_probabilities(SCHEDULE, 3, clock.STEPS, clock.ADDRESS_TRIES)
    joint = law.joint_counts(rates)
    total = law.total_counts(joint)
    exact = clock.law.exact_checks()
    if not exact or not all(exact.values()):
        raise ArithmeticError("The symbolic blank-seam identities failed")
    native_rates = resolving_columns(np.pi / 2, 0.5)
    changed_rates = resolving_columns(np.pi / 3, 0.25)
    panels = []
    for level in range(3):
        native = raw_journeys(level)
        changed = raw_journeys(level, changed_rates)
        panels.append(
            {
                "cells": federation(level).cells,
                "native": {"raw": native, "summary": count_panel(native, total, True)},
                "changed": {
                    "raw": changed,
                    "summary": count_panel(changed, total, False),
                },
            }
        )
    return {
        "schema": "oph.unconditioned-source-population.v1",
        "protocol_sha256": sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        "schedule": list(SCHEDULE),
        "width": 3,
        "runs_per_carrier": RUNS,
        "columns": {"native": native_rates, "changed": changed_rates},
        "traveller_probability": list(map(str, rates)),
        "predicted": {
            "mean_ordinary": str(sum(rates)),
            "mean_coincidence": str(sum(rates) / 2),
            "mean_total": str(3 * sum(rates) / 2),
            "total_central_95": [law.quantile(total, a) for a in (Q(1, 40), Q(39, 40))],
        },
        "apertures": apertures(),
        "panels": panels,
        "exterior": exterior(joint, total),
    }


def compare(fresh, saved):
    """Allow the established eight-tick platform variation in integrated exterior clocks."""
    # Serialized maps use strings for the two native rail values.
    fresh = json.loads(json.dumps(fresh))
    if set(saved) != set(fresh) or set(saved["exterior"]) != set(fresh["exterior"]):
        raise ValueError("The population receipt has a different schema")
    for k in fresh.keys() - {"exterior", "columns"}:
        if fresh[k] != saved[k]:
            raise ValueError(f"Source records or forecast changed in {k}")
    for arm, block in fresh["columns"].items():
        if set(saved["columns"]) != set(fresh["columns"]) or set(block) != set(
            saved["columns"][arm]
        ):
            raise ValueError("The resolving-column labels changed")
        if max(abs(v - saved["columns"][arm][k]) for k, v in block.items()) > 1e-11:
            raise ValueError("The full-operator coin calibration changed")
    new, old = fresh["exterior"], saved["exterior"]

    def ticks(a, b):
        if set(a) != set(b) or any(
            type(y) is not int or abs(x - y) > 8
            for k in a
            for x, y in zip(a[k], b[k], strict=True)
        ):
            raise ValueError("Exterior ticks changed beyond rounding allowance")

    if new["ordinary_mass"] != old["ordinary_mass"]:
        raise ValueError("The ordinary calibration stock changed")
    ticks(new["calibration"], old["calibration"])
    gains = [
        m / Q(old["ordinary_mass"]) for m in sphere.mass_lengths(old["calibration"])
    ]
    if old["gains"] != list(map(str, gains)):
        raise ValueError("Stored ordinary gains do not follow from the reference")
    residual = [Q(0), Q(0)]
    for a, b in zip(new["records"], old["records"], strict=True):
        if a.keys() != b.keys() or (a["count"], a["probability"]) != (
            b["count"],
            b["probability"],
        ):
            raise ValueError("A supported probability changed")
        ticks(a["read"], b["read"])
        for i, m in enumerate(sphere.mass_lengths(b["read"])):
            residual[i] = max(
                residual[i], abs(m - gains[i] * b["count"] / sum(SCHEDULE))
            )
    if (
        old["max_errors"] != list(map(float, residual))
        or max(residual) > sphere.TOLERANCE
    ):
        raise ValueError(
            "Saved exterior residuals disagree with the source predictions"
        )
    a, b = new["blind"], old["blind"]
    if (a["ordinary"], a["coincidence"]) != (b["ordinary"], b["coincidence"]):
        raise ValueError("Changed optical control stock")
    ticks(a["read"], b["read"])
    for m, amount, gain in zip(
        sphere.mass_lengths(b["read"]),
        (b["ordinary"], b["ordinary"] + b["coincidence"]),
        gains,
        strict=True,
    ):
        if abs(m - gain * amount / sum(SCHEDULE)) > sphere.TOLERANCE:
            raise ValueError("The recorded changed law fails its forecast")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = run()
    if args.write:
        RECEIPT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    else:
        compare(data, json.loads(RECEIPT.read_text()))
    print(
        json.dumps(
            {
                "predicted": data["predicted"],
                "panels": [
                    {a: panel[a]["summary"] for a in ("native", "changed")}
                    for panel in data["panels"]
                ],
                "max_exterior_errors": data["exterior"]["max_errors"],
            },
            indent=2,
        )
    )
