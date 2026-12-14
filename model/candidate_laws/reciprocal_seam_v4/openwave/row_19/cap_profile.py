"""Three nested Level 3 field readings. Profile bounds without a choice of shape."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import cos, sin
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
SRC = OUT.parents[1] / "row_26" / "smooth_cap.json"
PIN = "dda62954926b17792c9df2ae5ccbfa5ff0e72d3a8de7936ce7591cbeb58b4025"
ERR = F(1, 100000)
PRICE = F(1, 1000000)
RADII = ((156459, 200073), (207213, 256868), (278274, 308438))
WINDOWS = tuple((F(a, 10**6), F(b, 10**6)) for a, b in RADII)


def source():
    raw = SRC.read_bytes()
    assert sha256(raw).hexdigest() == PIN
    data = json.loads(raw, parse_float=F)
    rows = data["caps"][1:4]
    assert [len(row["faces"]) for row in rows] == [3, 5, 8]
    for row, (lo, hi) in zip(rows, WINDOWS, strict=True):
        a, _, b = row["endpoints_and_nominal"]
        assert 0 < lo < a["angle"] < b["angle"] < hi < 1
    return data, rows


def trig(t):
    # Alternating remainders for t in (0,1).
    s = t - t**3 / 6 + t**5 / 120 - t**7 / 5040
    c = 1 - t**2 / 2 + t**4 / 24 - t**6 / 720
    return s, s + t**9 / 362880, c, c + t**8 / 40320


def bounds(a, b, u, v):
    s1, S1, c1, C1 = trig(a)
    s2, S2, c2, C2 = trig(b)
    assert v > u > 0 and v * s2 > u * S1 and c1 > C2
    return (v * s2 - u * S1) / (C1 - c2), (v * S2 - u * s1) / (c1 - C2)


def envelope(values):
    # A lower bound on the inner secant, an upper bound on the outer.
    for (a, _), (_, b), u, v in zip(
        WINDOWS[:-1], WINDOWS[1:], values[:-1], values[1:], strict=True
    ):
        ratio = b / (a * (1 - b * b / 8))
        assert (v - ERR) / (u + ERR) > (ratio + 1 / ratio) / 2 > 1
    a, b, c = WINDOWS[0][0], WINDOWS[1][1], WINDOWS[2][0]
    low, mid, high = values
    return bounds(a, b, low + ERR, mid - ERR)[0], bounds(b, c, mid - ERR, high + ERR)[1]


def check(rows, remove):
    a, b, c = [row["slopes"][0] - remove * row["central"][0] for row in rows]
    left, right = envelope([a, b, c])
    assert left > F(".1448") and right < F(".1097")
    # Bound the middle cap from the other two, before comparing.
    limit = F(".01145" if remove else ".01151")
    x, y = envelope([a, limit + ERR, c])
    assert x > y and b - ERR > limit + F(".0006")
    return dict(
        slopes=list(map(float, (a, b, c))),
        inner_lower=float(left),
        outer_upper=float(right),
        predicted_middle_below=float(limit),
    )


def rival(rows):
    # Another actual stationary preparation, with the same face memberships.
    angles = [0.1573, 0.232, 0.2789]
    x = [0.0, *(1 - cos(t) for t in angles)]
    y = [
        0.0,
        *(
            float(sum(r["slopes"]) / 3) * sin(t)
            for r, t in zip(rows, angles, strict=True)
        ),
    ]
    w = [(y[i + 1] - y[i]) / (x[i + 1] - x[i]) for i in range(3)]
    assert all(
        float(r["endpoints_and_nominal"][0]["angle"])
        < a
        < float(r["endpoints_and_nominal"][2]["angle"])
        for r, a in zip(rows, angles, strict=True)
    )
    return dict(angles=angles, secants=w)


def run():
    data, rows = source()
    j = rows[1]["faces"]
    charge = sum(data["local_prices"][str(i)][0] for i in j)
    assert 25 < data["scale"] < 28
    band = 25 * (charge - len(j) * PRICE), 28 * (charge + len(j) * PRICE)
    assert F(".11995") < band[0] < band[1] < F(".13463")
    return dict(
        manifest_sha256=data["source"]["manifest_sha256"],
        input_sha256=PIN,
        faces=[r["faces"] for r in rows],
        angle_bounds_microradians=RADII,
        slope_error=float(ERR),
        per_face_error=float(PRICE),
        full=check(rows, 0),
        conditional=check(rows, 1),
        ordinary_middle_scaled=list(map(float, band)),
        equal_triplet_control=rival(rows),
        measured_excess_gravity=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
