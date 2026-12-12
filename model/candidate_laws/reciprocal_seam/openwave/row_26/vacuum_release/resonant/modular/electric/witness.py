"""Bounds for a compatible electric threshold on the 0–256 parity test."""

from hashlib import sha256
from math import erfc, sqrt, cosh, exp, log, isfinite
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAIRS = {1: (1, 2), 4: (6, 7)}
INPUT_HASH = "dd3a7cb9f6be9f0aa9049c6fd936d72f61caadb5167bb8401d469ca83177064c"
MANIFEST = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"


def require(test, reason):
    if not test:
        raise ValueError(reason)


def inputs():
    path = HERE.parents[1] / "readings.json"
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == INPUT_HASH, "visibility source")
    data = json.loads(raw)
    src = HERE.parents[5] / "runs" / "manifest.json"
    record = src.read_bytes()
    require(
        sha256(record).hexdigest() == MANIFEST == data["run"]["manifest_sha256"],
        "archive manifest",
    )
    reg = json.loads(record)
    require(reg["release"] == data["run"]["release"], "release")
    entry = next(x for x in reg["runs"] if x["level"] == 4 and x["seed"] == 2026120113)
    require(entry["archive_sha256"] == data["run"]["archive_sha256"], "archive")
    require(
        sha256((src.parent / entry["archive"]).read_bytes()).hexdigest()
        == entry["archive_sha256"],
        "wiring",
    )
    return data


def visibility(data, q):
    c = data["calibration"]
    sample = c["stationary"][str(q)]
    n = c["shots"]
    lo, hi = sample["low"]["count"], sample["high"]["count"]
    require(n == 2**38 and 0 <= lo < hi <= n, "invalid counts")
    eps = sqrt(log(2 * 16 / 0.01) / (2 * n)) + 1e-13
    f = (hi - lo) / n
    left, right = f - 2 * eps, f + 2 * eps
    require(
        0 < left < right < 1
        and max(abs(x - y) for x, y in zip([left, right], sample["gap"], strict=True))
        < 1e-10,
        "invalid visibility interval",
    )
    return left, right


def capacity(v):
    require(0 < v < 1, "visibility")
    return sum(t * log(2 * t) for t in ((1 - v) / 2, (1 + v) / 2))


def gain(d, ceiling, F):
    require(0 < d < 1 and 0 <= ceiling < F < 1, "no certified additional information")
    return d * (F - ceiling) ** 2 / 2


def tail(z):
    return erfc(z / sqrt(2)) / 2


def result(data, g):
    R, sigma = g["resistance"], g["sigma"]
    require(
        0 < R <= 4 / 5 and 0 < sigma and 6.6 <= sigma**2 <= 9 * sqrt(12) * (1 - R),
        "vacuum variance",
    )
    rows = {}
    for q, mid in ((1, 0.5), (4, -1.0)):
        lo, hi = visibility(data, q)
        mu, nu = g["means"][str(q)]
        require(
            abs((mu + nu) / 2 - mid) < 1e-9 and abs(nu - mu - q * (1 - R)) < 1e-9,
            "reflected pair",
        )
        p, r = tail((mid + 5 - mu) / sigma), tail((mid + 5 - nu) / sigma)
        require(0 < p < r < 1, "tail ordering")
        d = p + r
        ratio = 2 * sqrt(p * r) / d
        bound = 1 / cosh(5 * q / (18 * sqrt(12)))
        require(ratio <= bound, "likelihood ratio")
        rows[str(q)] = dict(
            interval=[lo, hi],
            thresholds=[mid - 5, mid + 5],
            bit_probability=d,
            sharp_tails=[p, r],
            visibility_upper=ratio,
            chart_gain=gain(d, ratio, lo),
            analytic_upper=bound,
            analytic_gain=gain(tail(5 / sqrt(6.6)), bound, lo),
        )
    baseline = []
    for i in [0, 1]:
        a, b = (capacity(row["interval"][i]) for row in rows.values())
        baseline.append(
            dict(five=log(2 + exp(max(a, b))), fourteen=log(6 + exp(a) + exp(b)))
        )
    # Every resonant pair has optimal weight >= 1/10.
    return dict(
        run=data["run"],
        source_sha256=INPUT_HASH,
        geometry=g,
        rows=rows,
        stock_capacity_bounds=baseline,
        minimum_extra_nats=sum(r["analytic_gain"] for r in rows.values()) / 10,
    )


def matches(got, recorded):
    if isinstance(got, dict):
        return (
            isinstance(recorded, dict)
            and got.keys() == recorded.keys()
            and all(matches(got[k], recorded[k]) for k in got)
        )
    if isinstance(got, list):
        return (
            isinstance(recorded, list)
            and len(got) == len(recorded)
            and all(matches(a, b) for a, b in zip(got, recorded))
        )
    if isinstance(got, float):
        return (
            isinstance(recorded, float)
            and isfinite(got)
            and abs(got - recorded) <= 1e-9 * abs(got)
        )
    return type(got) is type(recorded) and got == recorded
