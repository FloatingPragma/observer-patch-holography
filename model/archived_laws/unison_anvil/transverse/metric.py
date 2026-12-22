"""Infer a common response metric from triples of remote impulse readings."""

from collections import Counter
import json
from pathlib import Path
import sys
import numpy as np
from ...unison_counterflow.node import obs, Band
from ...unison_tally.meters import require
from ..weigh import agree
from .read import U


def inputs(row):
    return [obs(h / U) for _, h, _ in row["records"]]


def terms(a, b, c):
    return [a * a, b * b, c * c, 2 * a * b, 2 * b * c, 2 * c * a]


def equation(row):
    w = obs(row["records"][0][2] / U)
    return [*terms(*inputs(row)), -2 * w], w * w


def magnitude(x):
    return max(abs(x.l), abs(x.h))


def enclose(rows):
    # The numerical fit only supplies a candidate and a left multiplier.
    # Bound the residual and departure from the identity by interval arithmetic.
    a, b = zip(*(equation(r) for r in rows))
    require(len(a) >= 7, "insufficient measurements")
    mid = np.array([[v.mid() for v in x] for x in a])
    left = np.linalg.pinv(mid)
    point = left @ np.array([y.mid() for y in b])
    require(np.isfinite(point).all() and np.isfinite(left).all(), "finite fit")
    residual = [y - sum(float(z) * v for z, v in zip(point, x)) for x, y in zip(a, b)]
    gap = []
    delta = []
    for j, line in enumerate(left.tolist()):
        error = [int(k == j) - sum(c * x[k] for c, x in zip(line, a)) for k in range(7)]
        gap.append(sum(Band(magnitude(x)) for x in error).h)
        delta.append(magnitude(sum(c * y for c, y in zip(line, residual))))
    norm = max(gap)
    require(norm < 1, "inconclusive rank")
    radius = Band(max(delta)) / (Band(1) - norm)
    coeff = [
        obs(float(x), (Band(e) + r * radius).h) for x, e, r in zip(point, delta, gap)
    ]
    return coeff, norm


def lower(metric):
    a, b, c, x, y, z, _ = metric
    return min(
        (d - magnitude(e) - magnitude(f)).l
        for d, e, f in ((a, x, z), (b, y, x), (c, z, y))
    )


def predict(metric, impulses):
    R = metric[-1]
    require(R.l > 0, "reserve")
    S = sum(a * b for a, b in zip(metric[:6], terms(*impulses)))
    return S / ((R * R + S).root() + R)


def unit_solution(row):
    """Integer bounds at half a count. Is there one common work for G=I,R=1?"""
    data = row["records"]
    lo = max(0, max(2 * w - 1 for _, _, w in data))
    hi = min(2 * w + 1 for _, _, w in data)
    small = sum(max(0, abs(2 * h) - 1) ** 2 for _, h, _ in data)
    large = sum((abs(2 * h) + 1) ** 2 for _, h, _ in data)
    return lo <= hi and small <= hi * (4 * U + hi) and large >= lo * (4 * U + lo)


def compatible(records):
    """Require the same positive work along the three readouts of each preparation."""
    return all(
        min(w for _, _, w in row) > 0 and len({w for _, _, w in row}) == 1
        for row in records
    )


def analyze(data):
    rows = [row for r in data["pilot"].values() for row in r["mixed"]]
    coeff, gap = enclose(rows)
    info = dict(
        calibration=len(rows),
        unit=sum(map(unit_solution, rows)),
        bounds=[v.values() for v in coeff],
        gap=gap,
        eigenvalue_lower=lower(coeff),
    )
    cases = {}
    for key, panel in data["test"].items():
        c = Counter(panel["counts"])
        for example in panel["examples"]:
            c["rank3_uniform"] += int(compatible(example["records"]))
        for row in panel["mixed"]:
            c["unit"] += int(unit_solution(row))
            predicted = predict(coeff, inputs(row))
            # The three work readings first enter the score.
            work = [obs(w / U) for _, _, w in row["records"]]
            positive = predicted.l > 0
            c["positive"] += int(positive)
            c["work" if all(agree(predicted, w) for w in work) else "miss"] += 1
            if compatible([row["records"]]):
                c["uniform"] += 1
            if positive and all(agree(predicted, w) for w in work):
                c["resolved"] += 1
        cases[key] = dict(c)
    return dict(
        metric=info,
        cases=cases,
        witnesses={
            k: v["examples"][0] for k, v in data["test"].items() if v["examples"]
        },
    )


if __name__ == "__main__":
    data = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    report = analyze(data)
    print(report["metric"])
    for family in ("cross", "axial"):
        print(
            family,
            sum(
                (
                    Counter(c)
                    for k, c in report["cases"].items()
                    if k.startswith(family)
                ),
                Counter(),
            ),
        )
    Path(sys.argv[2]).write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
