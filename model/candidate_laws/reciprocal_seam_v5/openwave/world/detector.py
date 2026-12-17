"""A second-visit detector for the entire 15-home registered field family."""

import json
from collections import Counter
from functools import cache
from math import log1p

from . import eligibility, stress


def side(word):
    """Only four readings. Do not pass target link 11 to the rate decoder."""
    return tuple(word[i] for i in (4, 7, 9, 10))


def context(record):
    guard, left, middle, right = record
    if (
        guard not in (0, 3)
        or left not in (0, 4)
        or middle not in (0, 3)
        or right not in (0, 4)
    ):
        raise ValueError("Unregistered primary comparison")
    count = (left, middle, right).count(0)
    if guard != 3 or not count:
        raise ValueError("No matched reference")
    return right, count


def score(guard, setting, answer, calibration):
    """Linear estimate for an anonymous trial. Values outside [0,1] are intentional."""
    if guard not in (0, 3) or setting not in (0, 4) or not 0 <= answer <= 1:
        raise ValueError("Invalid reading")
    if guard == 0:
        return 0.0
    low, high = calibration[setting]
    return (high - answer) / (high - low)


def estimate(record, rate, calibration):
    """Return Pr(J=1) and the entropy slope in nats per unit increase in the rate."""
    t, z = context(record)
    low, high = calibration[t]
    if not low < high or not low - 1e-11 <= rate <= high + 1e-11:
        raise ValueError("Outside the calibrated range")
    return (high - rate) / (high - low), -log1p(1 / z) / (high - low)


@cache
def census():
    reg = stress.panel()
    i = reg[0].index(796)
    weights = eligibility.groups(reg)
    # Independent fresh cohorts. The second reading has no earlier position mark.
    readings = {f: stress.row(stress.probe(reg, f, stress.MAIN), i) for f in weights}
    return weights, readings


def report():
    weights, reads = census()
    assert {f[11] for f in reads} == {0, -3}
    classes = [
        [r[1] for f, r in reads.items() if f[11] == target] for target in (0, -3)
    ]
    assert min(classes[0]) > 0.31214 and max(classes[1]) < 0.14007
    pairs = [(f, f[:11] + (-3,) + f[12:]) for f in sorted(reads) if f[11] == 0]
    pairs = [(a, b) for a, b in pairs if b in reads]
    # Use the lexicographically first complete pair at each setting to
    # calibrate the two rates. Selection uses primary fields, not late rates.
    calibration = {}
    origins = {}
    for a, b in pairs:
        t = a[10]
        if t not in calibration:
            calibration[t] = (reads[b][1], reads[a][1])
            origins[t] = a
    for f, (_, rate, _) in reads.items():
        recovered = score(f[4], f[10], rate, calibration)
        assert abs(recovered - int(f[11] == -3)) < 1e-11
    eligible = {f for f in weights if f[4] == 3 and any(f[i] == 0 for i in (7, 9, 10))}
    assert eligible == {w for pair in pairs for w in pair}
    profiles = Counter()
    for a, b in pairs:
        t, z = context(side(a))
        assert weights[a] * z == weights[b] * (z + 1)
        for k in (0, 2):
            assert abs(reads[a][k] - reads[b][k]) < 1e-12
        _, slope = estimate(side(a), reads[a][1], calibration)
        for p in (0, 1, z / (2 * z + 1), 0.17, 0.83):
            mixed = (1 - p) * reads[a][1] + p * reads[b][1]
            assert abs(estimate(side(a), mixed, calibration)[0] - p) < 1e-11
        profiles[t, z, round(-slope, 10)] += 1

    return {
        "manifest": stress.stream.PIN,
        "pure_words_J0_J1": list(map(len, classes)),
        "unpaired_guard_zero": sum(f[4] == 0 for f in reads),
        "min_J0": round(float(min(classes[0])), 12),
        "max_J1": round(float(max(classes[1])), 12),
        "J0_calibration_words": {str(t): list(f) for t, f in origins.items()},
        "J1_J0_rates": {
            str(t): [round(float(x), 12) for x in ab] for t, ab in calibration.items()
        },
        "matched": len(pairs),
        "other_matched": len(pairs) - len(calibration),
        "E10_zero_count_negative_slope_pairs": [
            [*key, n] for key, n in sorted(profiles.items())
        ],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
