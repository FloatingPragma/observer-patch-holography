"""Pool eight independently sampled pairs of fringes to predict a new count test."""

import json
from cmath import phase
from itertools import pairwise
from math import asin, exp, sqrt

from .phase_order import INPUTS, cross
from .registration import HERE, digest
from .wave_map import EPS, N

FORECAST = HERE / "phase_order.json"
# Radius includes the 13-place probability rounding and a numerical allowance.
PILOT = 2.4e-8
METER = 6.5e-8
THRESHOLD = 0.99
NUM = 2e-12


def price(readings, edges):
    # Once the eight signs are identified, this is the same average as
    # using their fixed noiseless signs on the entire experiment.
    base = idle = 0j
    for e, d in readings.items():
        other = min(f for f in d["single"] if set(f).isdisjoint(e))
        a = cross(d["blank"], True)
        b = cross(d["single"][other], True)
        if edges[e]["price"] < 0:
            a, b = a.conjugate(), b.conjugate()
        base += a / 8
        idle += b / 8
    weak = min(abs(base), abs(idle))
    if weak < 0.249:
        raise ValueError("Poor mean contrast")
    return -phase(idle / base), 2 * asin(PILOT / (sqrt(2) * weak))


def predict(pilots, signed, table):
    val, error = price(pilots, signed["counts"]["edges"])
    # Each template is the sum of four signed pilots rounded at half a bin.
    # Use a uniform bound for every unknown pair and either age.
    scale = max(map(abs, table.values())) / 1e6
    tol = (
        2 * scale * error
        + 4e-6 * (val + error)
        + 2 * asin(2 * sqrt(2) * METER / THRESHOLD)
    )
    forecast = {key: 2 * val * d / 1e6 for key, d in table.items()}
    levels = sorted(forecast.values())
    gap = min(y - x for x, y in pairwise(levels))
    assert 0 < tol < gap / 2 and max(map(abs, levels)) < 0.02
    return {
        "unit": val,
        "error": error,
        "readings": forecast,
        "radius": tol,
        "min_gap": gap,
    }


def make():
    _, data, protocol = (json.loads(p.read_bytes()) for p in INPUTS)
    ref = json.loads(FORECAST.read_bytes())
    assert ref["inputs"] == {p.name: digest(p) for p in INPUTS}
    labs = {
        t: predict(d["on"], ref["receivers"][t], protocol["plans"]["6"]["tables"][t])
        for t, d in data["receivers"].items()
    }

    # Union bound through sign identification, pooled pilot and fresh
    # challenges including a 1 percent change, idle and calibration.
    def cost(m, n, e):
        return 2 * m * exp(-2 * n * (e - NUM) ** 2)

    failure = (
        cost(2 * 8 * (14 + 10) * 4, N, EPS)
        + cost(2 * 2 * 4, 8 * N, PILOT)
        + cost(2 * 4 * (2 * 162 + 2), N, METER)
    )
    return {
        "manifest_sha256": ref["manifest_sha256"],
        "forecast": digest(FORECAST),
        "receivers": labs,
        "failure_bound": failure,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
