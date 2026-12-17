"""Read reciprocal causal ranges. This module has no access to the array
locations, programmed offsets or gain table used to generate the means.
"""

import json
from fractions import Fraction as Q
from math import isqrt

from .registration import HERE, digest

DATA = HERE / "seam_flight_source.json"
ERROR = Q(2, 10**6)
SCALE = 10**9


def extract(samples, waits, unit, digits):
    ys = [Q(x, digits) for x in samples]
    times = [Q(t, unit) for t in waits]
    mass = sum(ys)
    if min(ys) < -ERROR or mass <= len(ys) * ERROR:
        raise ValueError("no positive retarded pulse")
    t = sum(x * y for x, y in zip(times, ys, strict=True)) / mass
    uncertainty = ERROR * sum(abs(x - t) for x in times) / (mass - len(ys) * ERROR)
    return t, uncertainty


def box(value, error):
    return value - error, value + error


def export(bounds):
    a, b = bounds
    return [int(a * SCALE // 1), -int(-b * SCALE // 1)]


def root(x):
    assert x >= 0
    return Q(isqrt(x.numerator * SCALE**2 // x.denominator), SCALE)


def norm(x, y):
    a, b = x
    c, d = y
    return root(a * a + c * c), root(b * b + d * d) + Q(1, SCALE)


def height(r, flat):
    a, b = r
    c, d = flat
    return root(a * a - d * d), root(b * b - c * c) + Q(1, SCALE)


def intersect(a, b):
    pair = max(a[0], b[0]), min(a[1], b[1])
    if pair[0] > pair[1]:
        raise ValueError("incompatible clock or range")
    return pair


def pair(data, receiver, name):
    table = data["trials"][receiver]

    def at(home):
        target = table[home]["receiver"]
        return extract(
            table[home]["means"][name],
            data["local_waits"][target],
            data["local_writes_per_unit"][target],
            data["digits"],
        )

    t, dt = at("L")
    u, du = at(receiver)
    return box((t + u) / 2, (dt + du) / 2), box((t - u) / 2, (dt + du) / 2)


def one_way(data, home):
    row = data["trials"][home]["L"]["transverse"]
    xs = [Q(t, data["local_writes_per_unit"][home]) for t in data["local_waits"][home]]
    h = xs[1] - xs[0]
    ys = [Q(y, data["local_digits"]) for y in row]
    error = Q(1, 10**8)
    mass = sum(ys)
    lower = mass - len(row) * error
    assert lower > 0 and min(ys) < 0

    def moment(k):
        values = [t**k for t in xs]
        m = sum(x * y for x, y in zip(values, ys, strict=True)) / mass
        return box(m, error * sum(abs(v - m) for v in values) / lower)

    delta = moment(1)
    second = moment(2)
    high = max(delta[0] ** 2, delta[1] ** 2)
    low = 0 if delta[0] <= 0 <= delta[1] else min(delta[0] ** 2, delta[1] ** 2)
    dist = (
        root(3 * (h * h + low - second[1])),
        root(3 * (h * h + high - second[0])) + Q(1, SCALE),
    )
    return delta, dist


def infer(data):
    # Only four scans in both directions train the range forecasts.
    r, lead_r = pair(data, "R", "plain")
    s, lead_s = pair(data, "S", "plain")
    a = height(pair(data, "R", "left")[0], r)
    b = height(pair(data, "R", "right")[0], r)
    assert b[0] > a[1] > 0
    near = b[0] - a[1], b[1] - a[0]
    far = b[0] + a[0], b[1] + a[1]
    rows = {}
    for home, flat, lead in [("R", r, lead_r), ("S", s, lead_s)]:
        one_clock, one_distance = one_way(data, home)
        intersect(one_clock, lead)
        intersect(one_distance, flat)
        pred = {"same": norm(flat, near), "flip": norm(flat, far)}
        if home == "S":
            pred["left"] = norm(flat, a)
            pred["right"] = norm(flat, b)
        # Deleting the odd response makes the pulse a superposition
        # weighted inversely by the two ranges, so its mean is harmonic.
        pred["even"] = tuple(
            2 * x * y / (x + y) for x, y in zip(pred["same"], pred["flip"], strict=True)
        )
        scans = {}
        common = lead
        for name in data["trials"][home]["L"]["means"]:
            distance, offset = pair(data, home, name)
            common = intersect(common, offset)
            scans[name] = export(distance)
            if name in pred:
                intersect(pred[name], distance)
        assert scans["same"][1] < scans["even"][0] < scans["flip"][0]
        # A common station-independent delay for switching the filters
        # can be compared without knowing either clock lead.
        timespan = (
            scans["flip"][0] - scans["same"][1],
            scans["flip"][1] - scans["same"][0],
        )
        rows[home] = {
            "local_one_way": {"lead": export(one_clock), "range": export(one_distance)},
            "reference_lead": export(lead),
            "common_lead": export(common),
            "predicted": {k: export(x) for k, x in pred.items()},
            "inferred": scans,
            "split": list(timespan),
        }
    assert rows["R"]["split"][0] > rows["S"]["split"][1]
    return {
        "time_denominator": SCALE,
        "maximum_mean_error": str(ERROR),
        "heights": [export(a), export(b)],
        "links": rows,
    }


def make():
    return {"means_sha256": digest(DATA), **infer(json.loads(DATA.read_bytes()))}


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
