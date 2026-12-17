"""Two received tags set the deadline for a return on P's bridge clock."""

import json
from fractions import Fraction as F
from hashlib import sha256
from math import erfc, sqrt

from .beam_tides import HERE, bounds, fixed
from .clock_triangle import calibrations, difference

RAW = HERE / "beam_gate_returns.json"
PIN = "43a11e0029d22c8ede8bcd0d4f01fd330ac5449aa3fb2039f415a310a86fdbc1"
DEADLINES = (F(3, 4), F(5, 4), F(7, 4), F(9, 4))


def tails():
    def q(x, v):
        return erfc(x / sqrt(2 * v)) / 2

    def signed(margin, offset, v):
        return (q(margin - offset, v) + q(margin + offset, v)) / 2

    tag = 2 * q(24, 22) + 2 * q(24, 16.778) + signed(72 - 1 / 162, 48 * 10 / 9, 41.585)
    relay = q(24 - 1 / 3, 10.853)
    pre = 2 * q(144, 22) + 2 * q(48, 16.778)
    direct = signed(144 - 1 / 162, 48 * 22 / 9, 43.835)
    # Correct relay sign forced in the comparison. Earlier checks
    # restrict its probability and are common to both descriptions.
    late = (1 / (162 * 32) + sqrt(q(144 - 48 * 37 / 36 - 0.024 - 32, 54.897))) ** 2
    assert tag < 0.000953 and relay < 4e-13 and pre < 2e-31 and direct < 0.0000142
    assert late < 4e-8
    return {
        "tag_pair_failure_upper": 0.000953,
        "relay_error_upper": 4e-13,
        "home_trigger_before_two_upper": 2e-31,
        "miss_direct_or_early_IK_upper": 0.0000142,
        "late_IK_error_upper": 4e-8,
        "correct_deadline_success_lower": 0.99903,
    }


def clock(marks, cal):
    def dt(key, i, j):
        x = difference(marks[key][j], marks[key][i])
        if x.lo <= 0:
            raise ValueError("Unresolved order")
        return x

    recv = dt("receive", 1, 2)
    sent = dt("send", 0, 1)
    z = (recv / cal["P"]["log_ratio"]) / (sent / cal["T"]["log_ratio"])
    ratios = {k: dt(k, 0, 2) / (fixed(2) * recv) for k in ("K", "J", "IK")}
    ratios["IK_late"] = dt("IK", 0, 3) / (fixed(2) * recv)
    return z, ratios, dt("K", 0, 1) / dt("K", 1, 2)


def gate(counts, total, ratios):
    records = {int(k): v for k, v in counts.items()}
    if sum(records.values()) != total or min(records.values()) < 0:
        raise ValueError("Lost trials")

    def hits(mask):
        return sum(v for k, v in records.items() if k & mask == mask)

    if hits(8 + 64 + 512) != total:
        raise ValueError("Earlier threshold requires finer event log")
    # Bits 0,1 both received. Each route requires correct relay and
    # quiet first sample. The last two IK bins are a union.
    responses = {"K": hits(31), "J": hits(227), "IK": hits(1795)}
    responses["IK_late"] = hits(2819) - hits(3843)

    def passes(k, q):
        x = ratios[k]
        if x.lo <= q < x.hi:
            raise ValueError("Deadline within calibration interval")
        return x.hi <= q

    return {
        "both_tags": hits(3),
        "first_success": responses,
        "gate_counts": {
            k: [
                sum(
                    v
                    for y, v in responses.items()
                    if y.split("_")[0] == k and passes(y, q)
                )
                for q in DEADLINES
            ]
            for k in ("K", "J", "IK")
        },
    }


def make():
    assert sha256(RAW.read_bytes()).hexdigest() == PIN
    doc = json.loads(RAW.read_bytes())
    cal = calibrations(doc)
    stages = {}
    for s, arms in doc["trials"].items():
        out = {}
        for arm, trial in arms.items():
            z, ratios, intervals = clock(trial["marks"], cal)
            out[arm] = {
                "received_over_sent_modular": bounds(z),
                "P_first_over_second_gap": bounds(intervals),
                "half_echo_over_received": {k: bounds(v) for k, v in ratios.items()},
                **gate(trial["events"], doc["copies"], ratios),
            }
        stages[s] = out
    return {
        "manifest_sha256": doc["manifest_sha256"],
        "sha256": PIN,
        "trials_per_arm": doc["copies"],
        "deadlines": list(map(float, DEADLINES)),
        "calibrated_passive_time": {k: bounds(v["idle"]) for k, v in cal.items()},
        "scope": "K, J and the prompt IK trials are insensitive to the active exchange after attachment. The last IK sample uses the held continuation with a bounded signed decision error on the active continuation.",
        "analytic_bounds": tails(),
        "stages": stages,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
