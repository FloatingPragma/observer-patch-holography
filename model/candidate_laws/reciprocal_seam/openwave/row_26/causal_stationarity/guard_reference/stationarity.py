"""Entropy slopes for the archived shared guard and exact likelihoods along ordered guard paths."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from sympy import factorint

from .camera import SHARED_GUARD, SHARED_GUARD_SCHEDULE, require
from .inference import measure


HERE = Path(__file__).resolve().parent


def opening_words(schedule, births):
    owners = sorted({a for edge in schedule for a in edge})
    words = []
    for opening in product(range(3), repeat=len(owners)):
        live = dict(zip(owners, opening, strict=True))
        signs = {}
        for a, b in schedule:
            if abs(live[a] - live[b]) == 2:
                signs[a, b] = int(live[a] == 2)
                live[a] = live[b] = 1
        if all(edge in signs for edge in births):
            words.append({"opening": "".join(map(str, opening)),
                          "birth_word": "".join(str(signs[e]) for e in births),
                          "preparation_weight": 5**opening.count(1)})
    return owners, words


def entropy_gradient(groups, agreement):
    """Coefficients of log primes in dH/dx with the conditional laws in each group fixed."""
    coefficients = Counter()
    for same, weights in groups.items():
        mass = agreement if same else 1 - agreement
        for w in weights:
            conditional = Fraction(w, sum(weights))
            p = mass * conditional
            derivative = conditional if same else -conditional
            for n, sign in ((p.numerator, -1), (p.denominator, 1)):
                for prime, multiplicity in factorint(n).items():
                    coefficients[int(prime)] += sign * derivative * multiplicity
    return {str(k): str(v) for k, v in sorted(coefficients.items()) if v}


def camera_gradients():
    # Bind the repository's LF text representation on both checkout platforms.
    raw = (HERE / "camera.json").read_bytes().replace(b"\r\n", b"\n")
    source = json.loads(raw)
    arm, = [a for a in source["apertures"] if tuple(map(tuple, a["births"])) == SHARED_GUARD]
    schedule = tuple(map(tuple, arm["schedule"]))
    require(schedule == SHARED_GUARD_SCHEDULE, "Different near camera schedule")
    owners, words = opening_words(schedule, SHARED_GUARD)
    weights = Counter()
    counts = Counter()
    for w in words:
        weights[w["birth_word"]] += w["preparation_weight"]
        counts[w["birth_word"]] += 1
    weighted = [weights[z] for z in ("00", "01", "10", "11")]
    visible = [counts[z] for z in ("00", "01", "10", "11")]
    require(weighted == arm["unreported_guards_summed"]["weights"] and visible ==
            measure(schedule, arm["birth_indices"], prior=(1, 1, 1))["weights"], "Different opening completions")
    agreement = Fraction(weighted[0] + weighted[3], sum(weighted))
    laws = {"signed_birth_word": {}, "uniform_visible_words_within_sign": {},
            "native_visible_words_within_sign": {}, "equiprobable_seven_slot_refinement": {}}
    for same in (True, False):
        labels = ("00", "11") if same else ("01", "10")
        loads = [w["preparation_weight"] for w in words if w["birth_word"] in labels]
        laws["signed_birth_word"][same] = [weights[s] for s in labels]
        laws["uniform_visible_words_within_sign"][same] = [1] * len(loads)
        laws["native_visible_words_within_sign"][same] = loads
        laws["equiprobable_seven_slot_refinement"][same] = [1] * sum(loads)
    return {
        "release": source["release"], "run": source["run"], "manifest_sha256": source["manifest_sha256"],
        "camera_receipt_sha256": sha256(raw).hexdigest(),
        "owners_in_opening_word_order": owners, "births": SHARED_GUARD,
        "observer0_opening_loads": [source["observer0_version_slot_opening"][str(a)][2] for a in owners],
        "accepted_openings": words, "distinct_words_by_sign": visible, "native_weights_by_sign": weighted,
        "all_distinct_openings": 3**len(owners), "all_equally_weighted_slots": 7**len(owners),
        "native_agreement_share": str(agreement),
        "derivative_nats_per_unit_increase_of_agreement_as_log_prime_coefficients":
            {name: entropy_gradient(groups, agreement) for name, groups in laws.items()},
    }


def path_schedule(intermediate):
    """Inner heads 0 and r+1 see the ordered guard chain before their two outer births."""
    require(isinstance(intermediate, int) and intermediate >= 0, "Invalid intermediate owner count")
    r = intermediate
    interior = [(i, i + 1) for i in range(r + 1)]
    return interior + [(0, r + 2), (r + 1, r + 3)], (r + 1, r + 2)


def path_counts(intermediate, single_weight, quiet_interior):
    """Endpoint comparisons must be quiet whenever both births occur, including when unread."""
    r, q = intermediate, single_weight
    require(isinstance(r, int) and r >= 0 and isinstance(q, int) and q >= 1, "Invalid path or prior")
    require(len(quiet_interior) == max(0, r - 1) and all(type(x) is bool for x in quiet_interior),
            "Specify a quiet or unread flag for each internal guard")
    if r == 0:
        return 1, 0
    low, middle, high = 1, q, 0
    for quiet in quiet_interior:
        add = 0 if quiet else low + high
        low, middle, high = low + middle, q * (low + middle + high) + add, middle + high
    return low + middle, middle + high


def path_series(q, quiet, maximum):
    """Independent second-order recurrence for the sum of agreement and disagreement weights."""
    values = [1, 2 * q + 1]
    for r in range(2, maximum + 1):
        values.append((q + 1) * values[-1] + (q if quiet else q + 2) * values[-2])
    return values[:maximum + 1]


def paths():
    samples = []
    for quiet in (True, False):
        sequence = path_series(5, quiet, 12)
        for r, d in enumerate(sequence):
            a, b = path_counts(r, 5, [quiet] * max(0, r - 1))
            require(a - b == 1 and a + b == d, "Recurrence disagrees with direct transfer")
            if not quiet:
                require(2 * d == 3 * 7**r - (-1)**r, "Unread closed form differs")
            samples.append({"intermediate_owners": r, "internal_guards": "quiet" if quiet else "unread",
                            "weights_00_01_10_11": [a, b, b, a], "prior_denominator": 7**(r + 4),
                            "conditional_same_sign": str(Fraction(a, d)),
                            "conditional_signed_current_covariance_in_e_squared": str(Fraction(1, 4*d))})
    return samples


def report():
    return {"near_archived_aperture": camera_gradients(), "ordered_path_predictions": paths()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = json.dumps(report(), indent=2) + "\n"
    if args.verify:
        require(output == (HERE / "stationarity.json").read_text(), "Different entropy or path likelihood")
        print("Verified the six-owner openings, four entropy derivatives and ordered guard transfers.")
    else:
        print(output, end="")
