"""Compare the frozen reconstructions with the interrupted releases and meters."""

import json
from cmath import phase
from fractions import Fraction
from math import asin, sqrt

import numpy as np

from .home_clock import LOCAL
from .phase_order import DEN, INPUTS
from .phase_price import FORECAST, METER, NUM, THRESHOLD
from .registration import HERE, digest
from .wave_map import EPS, N, counts, key

FILES = [
    HERE / (name + ".json")
    for name in (
        "phase_chart",
        "phase_checks",
        "phase_price",
        "phase_counts",
        "wave_tests",
    )
]


def angle(pair, n):
    z = [complex(2 * x / n - 1, 2 * y / n - 1) for x, y in pair]
    visibility = min(map(abs, z))
    if not THRESHOLD <= visibility <= 1.00001:
        raise ValueError("Meter outside its calibrated range")
    return phase(z[1] / z[0]), visibility


def tag(x, table, r):
    good = [h for h, y in table.items() if abs(x - y) <= r]
    if len(good) > 1:
        raise ValueError("Meter readings overlap")
    return good[0] if good else None


def meter(data, n, table, r, reference, opened):
    clicks = [angle(p, n) for p in data["challenge"]]
    readings = [z for z, _ in clicks]
    tags = [tag(x, table, r) for x in readings]
    if tags != opened:
        raise ValueError("Meter failed the hidden preparations")
    shift = [angle(p, n)[0] for p in data["perturbed"]]
    wrong = [tag(x, table, r) for x in shift]
    at_pk = angle(data["calibration"], n)[0]
    idle = angle(data["off"], n)[0]
    err = METER if n == N else NUM
    alpha = at_pk / (2 * reference)
    delta = asin(2 * sqrt(2) * err / THRESHOLD) / abs(reference)
    assert abs(idle) <= 2 * abs(reference) * delta
    return {
        "resolved": len(tags),
        "min_visibility": min(z for _, z in clicks),
        "residual": max(
            abs(table[t] - x) for t, x in zip(opened, readings, strict=True)
        ),
        "changed_rejected": wrong.count(None),
        "changed_correct": sum(p == q for p, q in zip(wrong, tags, strict=True)),
        "idle": idle,
        "direct_unit": alpha,
        "direct_band": [alpha - delta, alpha + delta],
    }


def prefixes(lab, frame, pred, challenge, to_private):
    scores = {}
    for name, test in challenge.items():
        plan = pred[name]
        groups = [
            sorted(key(*e.translate(to_private)) for e in group)
            for group in test["groups"]
        ]
        assert groups == plan["layers"] and len(groups) == len(test["stops"])
        matrix = [np.eye(9)]
        for rows in test["stops"]:
            block = np.zeros((9, 9))
            for i, hist in enumerate(rows[lab]):
                for code, j in counts(frame["levels"], hist).items():
                    if code != "." and LOCAL[i] != code[0]:
                        raise ValueError("Unknown launch")
                    block[i, i if code == "." else LOCAL.index(code[1])] = j / N
            matrix.append(block)
        p = np.array(plan["prefix"])
        assert np.array_equal(p > 0, np.array(matrix) > 0)
        err = np.array(matrix) - p
        assert abs(err).max() <= 9 * EPS
        shift = err @ np.array(frame["sites"])
        scores[name] = {
            "groups": test["groups"],
            "histograms": 9 * len(groups),
            "max_error": abs(err).max(),
            "max_centroid": np.linalg.norm(shift, axis=2).max(),
            "max_change": np.linalg.norm(np.diff(shift, axis=0), axis=2).max(),
        }
    return scores


def make():
    chart, trial, price, sample, pair = [json.loads(p.read_bytes()) for p in FILES]
    frame = json.loads(INPUTS[0].read_bytes())
    pred = json.loads(FORECAST.read_bytes())
    assert pred["inputs"] == {p.name: digest(p) for p in INPUTS}
    assert trial["forecast"] == price["forecast"] == digest(FORECAST)
    assert (
        trial["expanded"] == digest(FILES[0])
        and sample["comparison"] == digest(FILES[1])
        and sample["prediction"] == digest(FILES[2])
    )
    assert (
        len({q["manifest_sha256"] for q in [trial, frame, price, sample, pair, chart]})
        == 1
    )
    assert trial["resolution"] == DEN and sample["trials"] == N
    reports = {}
    for t, m in frame["receivers"].items():
        tr = str.maketrans(trial["names_by_team"][t], LOCAL)
        opened = [h.translate(tr) for h in trial["cases"]]
        forecasts = pred["receivers"][t]
        sweeps = prefixes(t, m, forecasts["predictions"], trial["sweeps"], tr)
        reference = float(Fraction(pair["signals"]["PK"][t][0]))
        f = price["receivers"][t]
        a = meter(trial["meter"][t], DEN, forecasts["meter"], 4e-8, reference, opened)
        b = meter(
            sample["receivers"][t], N, f["readings"], f["radius"], reference, opened
        )
        for reading, band in [
            (a, forecasts["precision"]["price_band"]),
            (b, [f["unit"] - f["error"], f["unit"] + f["error"]]),
        ]:
            x, y = reading["direct_band"]
            assert max(x, band[0]) < min(y, band[1])
            reading["field_to_idle"] = [x / band[1], y / band[0]]
        reports[t] = {"checks": sweeps, "precision": a, "counts": b}
    return {
        "manifest_sha256": trial["manifest_sha256"],
        "checksums": {p.name: digest(p) for p in [*INPUTS, FORECAST, *FILES]},
        "reports": reports,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
