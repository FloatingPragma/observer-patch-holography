"""Predict P's capped reply time on a fixed pair of electrical ports.

Forecast from A or C before decoding the independent first K hits.
The large experiment measures K. P is a finite implication, checked on
separate, smaller joint draws.
"""

import json
from hashlib import sha256
from itertools import pairwise
from math import erfc, exp, sqrt

from . import beam_parity as source
from .beam_tides import HERE, bounds
from .clock_triangle import calibrations, difference

RAW = HERE / "beam_source_returns.json"
PIN = "b0f971e4aba5b74ea8c62756a1c3bf0d2445a4c4b3220dbc9a6decbf2c526765"
EPS = 2.5e-7
PAIRS = [
    ("selected", "remaining"),
    *(
        (t + "+", t + "-")
        for t in ("both", "opposite", "GHI_only", "BFA_only", "exchange")
    ),
]


def coefficient(j):
    return erfc(j / (9 * sqrt(2 * 115 / 12))) / 2


def forecast(record, visit):
    results = {}
    for name, lab in record["receivers"].items():
        p, _ = source.measure(lab)
        results[name] = {
            k: 0.5 + sum(x * (coefficient(j) - 0.5) for j, x in enumerate(v[visit]))
            for k, v in p.items()
        }
    return results


def mark_check(marks, cal):
    # Every appointment must advance the local clock by one
    # calibrated phase step. The unknown phase offset cancels.
    steps = [difference(b, a) / cal["step"] for a, b in pairwise(marks)]
    if not all(x.lo <= 1 <= x.hi and x.hi - x.lo < 0.001 for x in steps):
        raise ValueError("Uneven P clock")
    return [min(bounds(x)[0] for x in steps), max(bounds(x)[1] for x in steps)]


def invert(s, costs=2):
    # Relative to the declared detector threshold. For unknown gain or
    # threshold this bounds the matched combination only.
    lo, hi = s - costs * EPS, s + costs * EPS
    if max(abs(lo), abs(hi)) >= 0.002 * 0.127:
        raise ValueError("Outside the calibrated density range")
    return [
        lo / (1152 * (0.127 if lo < 0 else 0.130)),
        hi / (1152 * (0.130 if hi < 0 else 0.127)),
    ]


def make():
    assert sha256(RAW.read_bytes()).hexdigest() == PIN
    d = json.loads(RAW.read_bytes())
    old = source.FILES[0]
    assert sha256(old.read_bytes()).hexdigest() == d["source"]
    prior = json.loads(old.read_bytes())
    assert prior["manifest_sha256"] == d["manifest_sha256"]
    cal = calibrations(d)["P"]
    N = d["attempts"]
    assert N == 2**48 and d["pilot"] == 576
    error = source.EPS * sum(0.5 - coefficient(j) for j in range(4))
    result = {}
    for i, (step, arms) in enumerate(d["trials"].items()):
        expected = forecast(prior, i + 6)
        group = {"settings": {}, "differences": {}}
        for k, trial in arms.items():
            clock = mark_check(trial["P_marks"], cal)
            replies = []
            checks = []
            for r in trial["polarities"]:
                assert sum(r["joint"].values()) == d["joint_checks"]
                replies.append(r["K_first"] / N)
                checks.append(
                    {
                        str(t): sum(v for j, v in r["joint"].items() if int(j) & t)
                        for t in (1, 2, 4, 8)
                    }
                )
            s = sum(replies) - 1
            local = sum(trial["local_K"]) / N - 1
            arm = {
                "K_correct_by_first": replies,
                "P_capped_prediction": [3 - x for x in replies],
                "paired_sum_minus_one": s,
                "remote_threshold_residual": invert(s),
                "local_sum_minus_one": local,
                "effective_gain_minus_one": invert(s - local, 4),
                "P_gaps_per_advance": clock,
                "K1_K2_P2_P3_checks": checks,
            }
            if k in expected["A"]:
                for e in expected.values():
                    assert abs(e[k] - replies[0]) < EPS + error
                    assert abs(1 - e[k] - replies[1]) < EPS + error
            group["settings"][k] = arm
        for a, b in PAIRS:
            high, low = (group["settings"][k]["P_capped_prediction"] for k in (a, b))
            estimate = [x - y for x, y in zip(high, low, strict=True)]
            prediction = {k: e[b] - e[a] for k, e in expected.items()}
            group["differences"][a] = {
                "first_minus_second": [a, b],
                "P_change_on_positive_from_earlier_source": prediction,
                "P_change_from_new_K_hits": estimate,
            }
        result[step] = group
    return {
        "manifest_sha256": d["manifest_sha256"],
        "receipt_sha256": PIN,
        "source_sha256": d["source"],
        "K_error_per_rate": EPS,
        "source_predictor_error_per_rate": error,
        "failure_bound_first_hits": 256 * exp(-2 * N * (EPS - 1e-12) ** 2),
        "P_bridge_calibration": bounds(cal["idle"]),
        "scope": "Capped at the third P write, retaining errors. A and C use the same preparations on different copies. The gain comparison uses a matched displacement. The threshold may drift between preparations.",
        "stages": result,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
