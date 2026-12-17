"""A local modular reference during waits and its conversion to active marks."""

import json
from math import atanh

from .phase_order import DEN, INPUTS
from .phase_price import FORECAST, NUM
from .registration import HERE, digest
from .wave_map import EPS, N

TEST = HERE / "phase_clock.json"


def read(clock, p, s):
    tag = s["cheaper"]
    values = [2 * r / N - 1 for _, r in s["stops"]]
    for exact, n in s["stops"]:
        assert abs(exact / DEN - n / N) < EPS
    x = clock["cross"]
    y = clock["double"]
    c = y / (2 * x) - 1
    predicted = 1 - (y - 2 * c * x) / (1 - c)
    assert all(abs(values[k] - predicted) < 4 * EPS for k in [0, 1, 3])
    assert abs(values[2] - predicted * (1 - 2 * x)) < 4 * EPS
    p0 = values[0]
    # These bounds use the measured prepared reference, so errors on the
    # angles used to *choose* its weights need not be counted a second time.
    r = 2 * EPS
    assert 0 < p0 - r < p0 + r < 1
    d = abs(p["price"])
    b = p["price_error"]
    lo, hi = (d - b) / (2 * atanh(p0 + r)), (d + b) / (2 * atanh(p0 - r))
    t = d / (2 * atanh(p0))
    assert 131 < lo < t < hi < 135
    u, v = clock["bounds"]
    assert abs((s["stops"][0][0] - s["stops"][1][0]) / DEN) < 2 * NUM
    return {
        "cheap": tag,
        "polarization": p0,
        "measured": values,
        "predicted": predicted,
        "idle_interval": t,
        "idle_bounds": [lo, hi],
        "conversion_to_active": [u / hi, v / lo],
    }


def make():
    data = json.loads(TEST.read_bytes())
    frame = json.loads(INPUTS[0].read_bytes())
    order = json.loads(FORECAST.read_bytes())
    assert (
        data["forecast"] == digest(FORECAST)
        and data["resolution"] == DEN
        and data["trials"] == N
    )
    out = {}
    for t, lab in data["receivers"].items():
        prices = order["receivers"][t]["counts"]["edges"]
        records = {}
        for e, s in lab.items():
            assert s["cheaper"] == e[int(prices[e]["price"] < 0)]
            assert set(e).isdisjoint(s["other"])
            records[e] = read(frame["receivers"][t]["clocks"][e], prices[e], s)
        out[t] = records
    all_rows = [d for x in out.values() for d in x.values()]
    return {
        "manifest_sha256": data["manifest_sha256"],
        "comparison": digest(TEST),
        "forecast": data["forecast"],
        "observers": out,
        "interval_hull": [
            min(d["idle_bounds"][0] for d in all_rows),
            max(d["idle_bounds"][1] for d in all_rows),
        ],
        "min_active_control": min(
            d["polarization"] - d["measured"][2] for d in all_rows
        ),
        "largest_drift": max(
            abs(d["polarization"] - d["measured"][k]) for d in all_rows for k in (1, 3)
        ),
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
