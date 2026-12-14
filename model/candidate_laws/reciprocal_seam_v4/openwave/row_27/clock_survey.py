"""A paired radial survey of one weighted null integral on optical controls."""

from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
from random import Random

from . import clock_null as models

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**8
SEED = 2026120113
BINS = 2048
CURVATURE = 66_000_000
ERROR = 0.25
W1, W2 = 2 / sqrt(3), 2 / sqrt(15)
GAIN = (W1 - W2) / 2


def radius(y):
    return sqrt(0.25 + 1 / (W1 - (W1 - W2) * y) ** 2)


def score(key, x):
    u = 2 * x - 3
    amplitude = {"base": 0, "old": 2000, "blind": 160000 * (u**2 - 3 / 11)}[key]
    n = amplitude * u * models.bump(u)
    return n + models.h(x) - models.h(1)


def survey(key, bins=BINS, seed=SEED):
    rng = Random(seed)
    total = 0
    for i in range(bins):
        a = rng.random()
        for u in (a, 1 - a):
            total += score(key, radius((i + u) / bins))
    return GAIN * total / (2 * bins)


def bound(bins=BINS):
    return GAIN * (ERROR + CURVATURE / (12 * bins**2))


def read():
    raw = models.OUT.read_bytes()
    data = json.loads(raw)
    assert data["measured_lapse"] is None
    rows = {}
    for key in data["synthetic"]:
        j = survey(key)
        rows[key] = {
            "estimate": round(UNIT * j),
            "lower": round(UNIT * (j - 0.5)),
            "upper": round(UNIT * (j + 0.5)),
        }
    return dict(
        input_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        bins=BINS,
        seed=SEED,
        curvature=CURVATURE,
        per_score_error=ERROR,
        synthetic=rows,
        observed_survey=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
