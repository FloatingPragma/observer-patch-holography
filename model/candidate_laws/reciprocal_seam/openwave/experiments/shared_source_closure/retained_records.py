"""Read the exterior charge from progressively richer records of the same events."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path

from . import native_aperture, outside_bit


def measure(records, visible):
    """Best charge error and first variation on the visible observer histories."""
    ordinary, tangent = Counter(), Counter()
    guesses = defaultdict(Counter)
    for h, first, second, charge, flux, sign, probability, _ in records:
        for message, weight in visible(h, first, second, charge, flux):
            if weight == 0:
                continue
            mass = probability * weight
            ordinary[message] += mass
            tangent[message] += sign * mass
            guesses[message][charge] += mass
    total = sum(ordinary.values())
    if total != 132 or sum(tangent.values()) != 0:
        raise ValueError("Missing ordinary openings or lost tangent weight")
    wrong = sum(sum(counts.values()) - max(counts.values()) for counts in guesses.values())
    exponents = native_aperture.slope(ordinary, tangent)
    return {
        "histories": len(ordinary),
        "ordinary_optimal_charge_error": str(wrong / total),
        "entropy_derivative_log_coefficients": {
            prime: str(Q(power) / total) for prime, power in exponents.items()
        },
    }


def signed_recovery(records):
    """Freeze the ordinary predictor and price every source direction independently."""
    ordinary = Counter()
    charge_counts = defaultdict(Counter)
    opening = defaultdict(Counter)
    for h, _, _, charge, _, _, probability, word in records:
        ordinary[h] += probability
        charge_counts[h][charge] += probability
        opening[word][h] += probability
    total = sum(ordinary.values())
    # Pick uniformly among the maximizers of the ordinary conditional count.
    # Score the frozen predictor against the actual exterior charge on each trial.
    guesses = {h: {q for q, k in c.items() if k == max(c.values())} for h, c in charge_counts.items()}
    errors = Counter()
    tangent = {}
    for h, _, _, charge, _, sign, probability, word in records:
        selected = guesses[h]
        loss = 1 - Q(charge in selected, len(selected))
        errors[word] += loss * probability
        tangent[word] = sign
    baseline = sum(errors.values()) / total
    by_score = Counter()
    for word, counts in opening.items():
        if sum(counts.values()) != 1:
            raise ValueError("An opening is missing conditional outcomes")
        # Differentiate the interior entropy from its own ordinary histogram.
        delta = {h: counts[h] - k / total for h, k in ordinary.items()}
        coefficients = native_aperture.slope(ordinary, delta)
        observed = -2 * (errors[word] - baseline)
        expected = {"2": str(observed)} if observed else {}
        if coefficients != expected:
            raise ValueError("The recovery error failed to predict the signed modular charge")
        by_score[observed] += 1
    derivative = sum(errors[w] * s for w, s in tangent.items()) / total
    return dict(
        tested_openings=len(opening), ordinary_frozen_error=str(baseline),
        directions_by_charge_in_ln2={str(k): n for k, n in sorted(by_score.items())},
        positive_tangent_error_derivative=str(derivative),
        positive_tangent_charge_in_ln2=str(-2*derivative),
        reweighted_bank_errors={
            str(x): str(sum((1+x*tangent[w])*errors[w] for w in opening) / total)
            for x in (Q(-1), Q(-1, 2), Q(0), Q(1, 2), Q(1))
        },
    )


def compare(sample):
    records = sample.records
    def read_message(choose):
        return measure(records, lambda h, a, b, q, f: [((h, choose(a, b, q, f)), 1)])

    menus = {
        "interior": read_message(lambda a, b, q, f: ()),
        "exterior_charge": read_message(lambda a, b, q, f: q),
        "first_birth_sign": read_message(lambda a, b, q, f: a),
        "second_birth_sign": read_message(lambda a, b, q, f: b),
        "rim_flux": read_message(lambda a, b, q, f: f),
        "unrelated_fair_bit": measure(records, lambda h, a, b, q, f:
                                      [((h, bit), Q(1, 2)) for bit in (0, 1)]),
    }
    # The independent flag specifies which acquired readings enter this receiver's
    # record. Repeating one successful or failed copy reveals no further charge.
    def tagged(p, copies, same):
        if same:
            flags = [((True,) * copies, p), ((False,) * copies, 1-p)]
        else:
            flags = [((True, True), p*p), ((True, False), p*(1-p)),
                     ((False, True), (1-p)*p), ((False, False), (1-p)**2)]
        return measure(records, lambda h, a, b, q, f:
                       [((h, flag, q if any(flag) else None), w) for flag, w in flags])

    sweep = []
    for p in (Q(0), Q(1, 4), Q(1, 2), Q(3, 4), Q(1)):
        one = tagged(p, 1, True)
        duplicate = tagged(p, 2, True)
        independent = tagged(p, 2, False)
        if one != duplicate:
            raise ValueError("Copying a recorded flag changed what an observer can learn")
        for reading, missing in ((one, 1-p), (independent, (1-p)**2)):
            coeff = reading["entropy_derivative_log_coefficients"]
            if coeff != ({"2": str(missing/66)} if missing else {}):
                raise ValueError("Held record mask missed the measured modular contrast")
            if Q(reading["ordinary_optimal_charge_error"]) != missing * Q(25, 66):
                raise ValueError("Best possible missed charge differs from the held prediction")
        sweep.append(dict(retention=str(p), one=one, duplicate=duplicate, independent=independent))

    stops = len(records[0][0][1])
    history = []
    for k in range(1, stops + 1):
        def prefix(h, first, second, charge, flux):
            gauss, visits = h
            return [((gauss, visits[:k]), 1)]
        history.append({"recorded_visits": k, **measure(records, prefix)})
    return dict(exterior_owner=sample.exterior_owner, port=sample.rim, signed_recovery=signed_recovery(records),
                native_messages=menus, interior_history=history, retention=sweep)


def run(archive):
    aperture = json.loads((outside_bit.HERE / "native-balls.json").read_bytes())
    source = json.loads((outside_bit.HERE / "comparisons.json").read_bytes())["paired_guard_preparation"]
    panels = [compare(outside_bit.acquire(archive, cut, aperture, source)) for cut in (3000, 7904)]
    if panels[0] != panels[1]:
        raise ValueError("Native receiver histories differ across release cuts")
    return dict(manifests=outside_bit.sphere.MANIFESTS, **panels[0])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=outside_bit.sphere.DEFAULT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(run(args.archive), indent=2) + "\n"
    path = outside_bit.HERE / "retained-records.json"
    if args.write:
        path.write_text(result)
    elif path.read_text() != result:
        raise SystemExit("The receiver recovery calibration changed")
    print("Verified signed recovery, eight native visits and five retention settings on both cuts.")
