"""Place both routes in one frame. Predict the four remaining squares."""

import json
from fractions import Fraction as F
from itertools import combinations, pairwise
from math import prod

from .contrast_bounds import ONE, ZERO, ball
from .joint_score import TALLY
from .registration import HERE, digest

TIE = HERE / "joint_tie.json"
INPUT = HERE / "joint_score.json"
OUT = HERE / "joint_frame.json"
PAIRS = ("XW", "XZ", "TW", "TZ")


def mix(rows, home):
    # Multiply the measured terminal sign by the chosen turn signs.
    first = F(0)
    second = F(0)
    for r in rows:
        seq = r["counts"][home]
        assert sum(seq) == TALLY and min(seq) >= 0
        hits = TALLY - seq[0]
        assert F(hits, TALLY) > F(62, 1000)
        value = F((sum(seq[1::2]) - sum(seq[2::2])) * prod(r["pulses"].values()), hits)
        if len(r["pulses"]) == 2:
            first -= 3 * value / 8
        else:
            second += 3 * value / 8
    return first, second


def metric(val, radius):
    m = val["gram"]
    u, v, w = [ball(F(m[i][j]), radius) for i, j in combinations(range(3), 2)]
    vol = ball(F(val["volume"]), 2 * radius)
    den = (ONE - u.square()).root()
    return u, v, w, vol, den


def frame(data, signal, radius, mirror=False):
    # P is the origin. The first two turns on PT define x and +y.
    u, v, w, vol, s = metric(data["PT"], radius)
    h, l, k, p, d = metric(data["VZ"], radius)
    r = ball(signal[0], radius)
    j = ball(-signal[1] if mirror else signal[1], 2 * radius)
    # P->W in these coordinates. It is a unit by preparation.
    b = [ZERO - h, (r + u * h) / s, j / s]
    assert (
        sum((x.square() for x in b), ZERO).lo
        <= 1
        <= sum((x.square() for x in b), ZERO).hi
        or radius == 0
    )
    # The first step on VZ is -x. Rotate the two remaining coordinates
    # using the unit transverse direction of b and its signed normal.
    m = (k - h * l) / d
    n = p / d
    y, z = b[1] / d, b[2] / d
    e = [ZERO - l, m * y + n * z, m * z - n * y]
    x = [ONE + u, s, ZERO]
    c = [v, (w - u * v) / s, vol / s]

    def add(a, b):
        return [aa + bb for aa, bb in zip(a, b, strict=True)]

    pts = {
        "P": [ZERO] * 3,
        "V": [ONE, ZERO, ZERO],
        "X": x,
        "T": add(x, c),
        "W": b,
        "Z": add(b, e),
    }

    def diff(i, j):
        return [a - b for a, b in zip(pts[i], pts[j], strict=True)]

    squares = {a + b: sum((r.square() for r in diff(a, b)), ZERO) for a, b in PAIRS}
    return pts, squares


def center(x):
    return float((x.lo + x.hi) / 2)


def make():
    data, tie = [json.loads(f.read_bytes()) for f in (INPUT, TIE)]
    assert (
        tie["input"] == digest(INPUT)
        and tie["manifest_sha256"] == data["manifest_sha256"]
    )
    assert tie["trials"] == TALLY
    results = {}
    rad = F(19, 10**6)
    for home, site in data["homes"].items():
        motions = site["motions"]
        assert all(1.5 * q["mean_radius"] < float(rad) for q in motions.values())
        sig = mix(tie["records"], home)
        pts, squares = frame(motions, sig, rad)
        centers, best = frame(motions, sig, F(0))
        _, alt = frame(motions, sig, rad, mirror=True)
        interval = ball(
            F(sum(site["interval"]) / 2),
            F((site["interval"][1] - site["interval"][0]) / 2) + F(1, 10**10),
        )
        velocities = {}
        for tag, q in motions.items():
            h = q["history"]
            velocities[tag] = [
                [
                    ((x - y) / interval).report()
                    for x, y in zip(pts[b], pts[a], strict=True)
                ]
                if a != b
                else [[0, 0]] * 3
                for a, b in pairwise(h)
            ]
        results[home] = {
            "mixed": [float(z) for z in sig],
            "coordinates": {k: [x.report() for x in v] for k, v in pts.items()},
            "centers": {k: [center(x) for x in v] for k, v in centers.items()},
            "velocities": velocities,
            "predictions": {k: center(v) for k, v in best.items()},
            "bounds": {k: v.report() for k, v in squares.items()},
            "flip": {k: v.report() for k, v in alt.items()},
        }
    return {
        "manifest_sha256": data["manifest_sha256"],
        "input": digest(INPUT),
        "tie": digest(TIE),
        "homes": results,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
