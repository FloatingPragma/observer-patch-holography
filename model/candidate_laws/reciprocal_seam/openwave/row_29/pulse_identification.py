"""Identify a single clockwise or anticlockwise launch from finite local seam records."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from ..receipts import matches
from ..row_04.phase_domain import require
from .camera_pulse import load_chart
from .wave_observability import RECEIVERS, component_gram, private_seam
from .wave_ranging import charge_launches


OUT = Path(__file__).with_name("pulse-identification.json")
WAITS = (8, 24, 70, 140)
THRESHOLDS = (Fraction(1, 9), Fraction(1, 3), Fraction(1))
COMPARISON_ERRORS = (Fraction(1, 1000), Fraction(1, 100), Fraction(1, 20))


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


def possible_reports(values, scale, threshold, error):
    """Bit sets for negative (1), quiet (2) and positive (4) under a bounded input error."""
    require(threshold > 0 and error >= 0, "Invalid signed comparator calibration")
    cutoff = threshold.numerator * error.denominator * scale
    allowance = error.numerator * threshold.denominator * scale
    middle = values * threshold.denominator * error.denominator
    low, high = middle - allowance, middle + allowance
    # Quiet has two open endpoints. The signed reports include their threshold.
    return ((low <= -cutoff).astype(np.uint8)
            + 2 * ((low < cutoff) & (high > -cutoff)).astype(np.uint8)
            + 4 * (high >= cutoff).astype(np.uint8))


def worst_pairs(nominal, possible, faults):
    """Minimum distances for independent analog uncertainty plus ternary substitutions."""
    count, width = nominal.shape
    require(count >= 2 and 0 <= faults <= width, "Invalid source count or fault budget")
    min_box, min_margin = width + 1, width + 1
    for i, true in enumerate(nominal):
        # Two uncertain sources need different reports precisely at the coordinates
        # where their sets of permitted symbols are disjoint.
        box = ((possible[i] & possible) == 0).sum(axis=1)
        box[i] = width + 1
        j = int(box.argmin())
        if box[j] < min_box:
            min_box, box_pair = int(box[j]), (i, j)
        # An adversary minimizes distance to a nominal rival minus distance to truth.
        # Each differing position favors truth (+1) if forced, the rival (-1) if its
        # symbol can be reached, or neither (0). A digital substitution flips a +1
        # to -1 first, then a 0 to -1, whichever gives the larger gain.
        different = nominal != true
        forced = (different & (possible[i] == true)).sum(axis=1)
        rival = (different & ((possible[i] & nominal) != 0)).sum(axis=1)
        neutral = different.sum(axis=1) - forced - rival
        flips = np.minimum(faults, forced)
        margin = forced - rival - 2 * flips - np.minimum(faults - flips, neutral)
        margin[i] = width + 1
        j = int(margin.argmin())
        if margin[j] < min_margin:
            min_margin, nominal_pair = int(margin[j]), (i, j)
    return min_box, box_pair, min_margin, nominal_pair


def margin_witness(nominal, possible, labels, pair, faults, margin):
    """Construct allowed input reports and substitutions that attain the nominal margin."""
    i, j = pair
    true, rival = nominal[i], nominal[j]
    allowed = possible[i]
    reports = true.copy()
    for k in np.flatnonzero(true != rival):
        if allowed[k] & rival[k]:
            reports[k] = rival[k]
        else:
            third = 7 ^ int(true[k]) ^ int(rival[k])
            if allowed[k] & third:
                reports[k] = third
    require(np.all(allowed & reports), "Witness exceeds the comparison-error allowance")
    changed = np.flatnonzero(reports != true)
    first = np.flatnonzero((true != rival) & (reports == true))
    then = np.flatnonzero((true != rival) & (reports != true) & (reports != rival))
    positions = np.concatenate((first, then))[:faults]
    reports[positions] = rival[positions]
    distances = (nominal != reports).sum(axis=1)
    require(distances[j] - distances[i] == margin, "Reported margin cannot be attained")
    return {"true": labels[i], "rival": labels[j], "analog_changes_from_nominal": changed.tolist(),
            "substituted_positions": positions.tolist(), "distance_to_true": int(distances[i]),
            "distance_to_rival": int(distances[j]),
            "nearest_nominal_sources": [labels[k] for k in np.flatnonzero(distances == distances.min())]}


def box_witness(possible, labels, pair, closest):
    """Construct two allowed source records at the reported minimum set distance."""
    i, j = pair
    intersection = possible[i] & possible[j]

    def choose(allowed):
        # Choose a common symbol wherever possible, then the least allowed bit.
        chosen = np.where(intersection != 0, intersection, allowed)
        return chosen & (np.bitwise_not(chosen) + 1)

    left, right = choose(possible[i]), choose(possible[j])
    different = np.flatnonzero(left != right)
    require(len(different) == closest, "The smallest set distance is unattained")
    shared = left.copy()
    halfway = different[:(closest + 1) // 2]
    shared[halfway] = right[halfway]
    costs = ((possible & shared) == 0).sum(axis=1)
    require((costs[i], costs[j]) == (len(halfway), closest - len(halfway)),
            "The shared uncertainty-aware record is inconsistent")
    return {"sources": [labels[i], labels[j]], "substitutions_to_one_common_record": [int(costs[i]), int(costs[j])]}


def comparison_error_audit(response_rows, scales, threshold, library, labels, faults):
    positive = np.concatenate(response_rows, axis=1)
    values = np.vstack((np.zeros_like(positive[:1]), positive, -positive))
    scale = np.array(scales, dtype=object)
    nominal = possible_reports(values, scale, threshold, Fraction(0))
    for symbols, (p, n) in zip(nominal, library, strict=True):
        unpacked = [4 if p >> k & 1 else 1 if n >> k & 1 else 2 for k in reversed(range(len(symbols)))]
        require(np.array_equal(symbols, unpacked), "Comparison calibration differs from nominal decoder")
    panels = []
    for error in COMPARISON_ERRORS:
        possible = possible_reports(values, scale, threshold, error)
        closest, box_pair, margin, pair = worst_pairs(nominal, possible, faults)
        panels.append({
            "absolute_contrast_error": str(error), "sufficient_absolute_error_per_raw_seam_word": str(error / 12),
            "minimum_disjoint_reports_between_sources": closest,
            "attaining_uncertainty_aware_comparison": box_witness(possible, labels, box_pair, closest),
            "uncertainty_aware_correction_radius": (closest - 1) // 2 if closest else None,
            "worst_nominal_rival_minus_true_distance": margin,
            "attaining_nominal_comparison": margin_witness(nominal, possible, labels, pair, faults, margin)})
    return {"threshold": str(threshold),
            "contrast_error_model": "Independent additive errors on the parked-subtracted readings before thresholding, "
                                    "in magnetic words. Each reading is three times the signed sum of four seam words.",
            "uncertainty_aware_distance": "Number of reports outside the candidate's per-coordinate allowed sets.",
            "digital_substitution_budget": faults, "panels": panels}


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

    def seam_changes(field):
        for _ in range(held_ticks):
            previous = [field.read(*seam) for seam in seams]
            field.step(Fraction(1, 3))
            yield [field.read(*seam) - e for seam, e in zip(seams, previous, strict=True)]

    for sign in (-1, 1):
        prefix = "+" if sign > 0 else "-"
        references, _, parked, arms = charge_launches(camera, edges, faces, ids, orientation=sign)
        idle = list(seam_changes(parked))
        nonzero_idle = sum(v != 0 for row in idle for v in row)
        require(nonzero_idle > 0, "Parked reference never varies at the enrolled receivers")
        closest_faces = [i for i in ids if prefix + str(i) in pair and i not in choices]
        for sender in (*choices, *closest_faces):
            word = (0, 0)
            for n, (sent, blank) in enumerate(zip(seam_changes(arms[sender]), idle, strict=True)):
                read = [3 * (x - b) for x, b in zip(sent, blank, strict=True)]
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
            "nonzero_parked_seam_changes": nonzero_idle,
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
    response_rows, scales = [], []
    for tick, (response, scale) in enumerate(forecast(gram, heads, max(WAITS)), 1):
        response_rows.append(response.T)
        scales.extend([scale] * len(heads))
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
        "bounded_comparison_errors": comparison_error_audit(
            response_rows, scales, THRESHOLDS[0], library, hypotheses, final_panel["guaranteed_correctable_reports"]),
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
        print("Verified signed launches, comparison-error bounds, eight-report correction and the nine-report ambiguity.")
    else:
        print(json.dumps(report, indent=2))
