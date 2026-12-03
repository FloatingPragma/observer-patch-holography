"""Identify a single clockwise or anticlockwise launch from finite local seam records."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from ...electric import ElectricField
from ..receipts import matches
from ..row_04.phase_domain import require
from .camera_pulse import load_chart
from .wave_observability import RECEIVERS, component_gram, private_seam
from .wave_ranging import charge_launches


OUT = Path(__file__).with_name("pulse-identification.json")
WAITS = (8, 24, 70, 140)
THRESHOLDS = (Fraction(1, 9), Fraction(1, 3), Fraction(1))


def forecast(gram, heads, ticks):
    """Three rows of the exact symmetric loop-to-magnetometer transfer per wait."""
    # A positive completed circuit releases E0 = 3 C e_j and B0 = 0.
    # B1 = -K e_j, K=C.T C. At wait n we store (9**(n-1)) times B_n.
    present = -gram[list(heads)].astype(object)
    previous = np.zeros_like(present)
    scale = 1
    connections = [(np.flatnonzero(row), row[row != 0].astype(object)) for row in gram]
    for _ in range(ticks):
        yield present, scale
        applied = np.stack([present[:, sites] @ weights for sites, weights in connections], axis=1)
        following = 18 * present - applied - 81 * previous
        previous, present = present, following
        scale *= 9


def add_symbols(words, numerators, scale, threshold):
    """Append each receiver's ternary report to the two disjoint bit masks."""
    positive, negative = words
    scaled = numerators * threshold.denominator
    cutoff = threshold.numerator * scale
    return ((positive << 1) | (scaled >= cutoff), (negative << 1) | (scaled <= -cutoff))


def distance(first, second):
    return ((first[0] ^ second[0]) | (first[1] ^ second[1])).bit_count()


def separation(words, hypotheses, source):
    minimum = [None] * len(words)
    least = None
    pair = None
    for i, first in enumerate(words):
        for j in range(i):
            errors = distance(first, words[j])
            if least is None or errors < least:
                least, pair = errors, [hypotheses[j], hypotheses[i]]
            if minimum[i] is None or errors < minimum[i]:
                minimum[i] = errors
            if minimum[j] is None or errors < minimum[j]:
                minimum[j] = errors
    same = [label for label, word in zip(hypotheses, words, strict=True) if word == words[source]]
    return {
        "different_records": len(set(words)),
        "uniquely_identified": sum(d > 0 for d in minimum),
        "corrects_one_wrong_report": sum(d >= 3 for d in minimum),
        "global_minimum_distance": least,
        "guaranteed_correctable_reports": (least - 1) // 2 if least else None,
        "pair_at_minimum_distance": pair,
        "compatible_with_blank": sum(d == (0, 0) for d in words),
        "rank49_forward_nearest_rival_distance": minimum[source],
        "rank49_forward_compatible": same,
    }


def change_report(word, index):
    """Replace one ternary report with a different valid report."""
    positive, negative = word
    bit = 1 << index
    return (positive ^ bit, negative & ~bit)


def decode(word, library):
    errors = [distance(word, candidate) for candidate in library]
    best = min(errors)
    return best, [i for i, d in enumerate(errors) if d == best]


def copy_disagreements(first, second, count, width):
    """Replace the earliest differing ternary symbols with the corresponding rival reports."""
    remaining = (first[0] ^ second[0]) | (first[1] ^ second[1])
    require(0 <= count <= remaining.bit_count() and remaining.bit_length() <= width,
            "Insufficient differing reports or invalid acquisition width")
    mask = 0
    indices = []
    for _ in range(count):
        length = remaining.bit_length()
        bit = 1 << (length - 1)
        remaining ^= bit
        mask |= bit
        indices.append(width - length)
    return tuple((a & ~mask) | (b & mask) for a, b in zip(first, second, strict=True)), indices


def native_checks(camera, edges, faces, launch, ids, expected, library, hypotheses, panel):
    """Decode held native waveforms and a midway record between two closest native releases."""
    choices = (launch, ids[0], ids[-1])
    require(len(set(choices)) == len(choices), "Held circuits coincide")
    seams = [private_seam(faces, i) for i in RECEIVERS]
    held_ticks = max(WAITS)
    width = held_ticks * len(seams)
    radius = panel["guaranteed_correctable_reports"]
    require(radius is not None and 0 < radius < width, "Final library has no positive correction radius")
    pair = panel["pair_at_minimum_distance"]
    # Keep the same eight-time corruption schedule on all six preselected trials.
    faults = [(i + 1) * width // (radius + 1) for i in range(radius)]
    native_words = {"parked": (0, 0)}
    checks = []
    for sign in (-1, 1):
        prefix = "+" if sign > 0 else "-"
        references, _, parked, arms = charge_launches(camera, edges, faces, ids, orientation=sign)
        closest_faces = [i for i in ids if prefix + str(i) in pair and i not in choices]
        for sender in (*choices, *closest_faces):
            # The updates are linear in the two field words. On a matched pair the
            # entire difference evolves under the same native step after release.
            difference = {e: arms[sender].read(*e) - parked.read(*e) for e in edges}
            probe = ElectricField(edges, difference, faces=faces)
            word = (0, 0)
            for n in range(held_ticks):
                old = [probe.read(*e) for e in seams]
                probe.step(Fraction(1, 3))
                read = [3 * (probe.read(*e) - v) for e, v in zip(seams, old, strict=True)]
                if sender in expected:
                    target = [sign * v for v in expected[sender][n]]
                    require(read == target, f"Native receiver differs on circuit {sender} at step {n+1}")
                for v in read:
                    word = add_symbols(word, v.numerator, v.denominator, THRESHOLDS[0])
            label = prefix + str(sender)
            native_words[label] = word
            require(library[hypotheses.index(label)] == word, "Native word differs from its forecast")
            if sender not in choices:
                continue
            clean_errors, clean = decode(word, library)
            fault_errors, faulty = decode(change_report(word, width // 2), library)
            corrupted = word
            for index in faults:
                corrupted = change_report(corrupted, width - 1 - index)
            worst_errors, recovered = decode(corrupted, library)
            require((clean_errors, fault_errors, worst_errors) == (0, 1, radius)
                    and clean == faulty == recovered == [hypotheses.index(label)],
                    "Held launch cannot be decoded across the injected faults")
            checks.append({"sender": sender, "orientation": sign, "decoded": label,
                           "errors_at_clean_single_and_guaranteed_radius": [clean_errors, fault_errors, worst_errors]})
    first, second = (native_words[label] for label in pair)
    halfway = radius + 1
    require(distance(first, second) == 2 * halfway == panel["global_minimum_distance"],
            "Chosen native pair does not realize the even minimum distance")
    midpoint, changed = copy_disagreements(first, second, halfway, width)
    best, ties = decode(midpoint, library)
    require(best == halfway == distance(midpoint, second) and set(pair) <= {hypotheses[j] for j in ties},
            "Midway reports do not realize the predicted ambiguity")
    return {"reference_stations": references, "native_signed_launches": 2 * len(ids),
            "withheld_updates": held_ticks, "faulty_report_indices_from_zero": faults, "decoded_trials": checks,
            "midway_ambiguity": {"native_pair": pair, "changed_indices_from_first_from_zero": changed,
                                 "report_order": "chronological, in the listed receiver order within each wait",
                                 "distance_to_each": best, "nearest_sources": [hypotheses[j] for j in ties]}}


def result():
    camera, edges, faces, launch = load_chart()
    ids, gram = component_gram(faces, launch)
    heads = [ids.index(i) for i in RECEIVERS]
    hypotheses = ["parked", *[f"+{i}" for i in ids], *[f"-{i}" for i in ids]]
    source = hypotheses.index(f"+{launch}")
    zeros = np.zeros(len(ids), dtype=object)
    words = {t: (zeros.copy(), zeros.copy()) for t in THRESHOLDS}
    expected = {i: [] for i in (launch, ids[0], ids[-1])}
    panels = []
    for tick, (response, scale) in enumerate(forecast(gram, heads, max(WAITS)), 1):
        for i, trace in expected.items():
            trace.append([Fraction(v, scale) for v in response[:, ids.index(i)]])
        for t in THRESHOLDS:
            for samples in response:
                words[t] = add_symbols(words[t], samples, scale, t)
            if tick in WAITS:
                positive, negative = words[t]
                records = [(0, 0), *zip(positive, negative, strict=True), *zip(negative, positive, strict=True)]
                panels.append({"updates": tick, "threshold": str(t), **separation(records, hypotheses, source)})
    positive, negative = words[THRESHOLDS[0]]
    library = [(0, 0), *zip(positive, negative, strict=True), *zip(negative, positive, strict=True)]
    final_panel, = [p for p in panels if p["updates"] == max(WAITS) and p["threshold"] == str(THRESHOLDS[0])]
    return {
        "manifest_sha256": camera["manifest_sha256"], "rank49_face": launch, "faces": list(ids),
        "receivers": [[i, *private_seam(faces, i)] for i in RECEIVERS],
        "readout": "Three times the oriented one-step seam change relative to the parked copy, "
                   "in magnetic words with electric inputs in thirds of e. "
                   "Report positive or negative at and beyond threshold, otherwise quiet.",
        "candidate_launches": len(hypotheses), "panels": panels,
        "native_launches_and_held_decoding": native_checks(camera, edges, faces, launch, ids, expected,
                                                           library, hypotheses, final_panel),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    report = result()
    if args.verify:
        require(matches(OUT, report), "Different finite local pulse records")
        print("Verified signed launches, eight-report correction and the nine-report ambiguity.")
    else:
        print(json.dumps(report, indent=2))
