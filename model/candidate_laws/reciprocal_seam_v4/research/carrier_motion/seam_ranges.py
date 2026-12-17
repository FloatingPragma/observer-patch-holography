"""Two independent clock trees and a held pair. Only the signed scans enter."""

import json
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations

from . import seam_flight as flight
from .registration import HERE, digest

INPUT = HERE / "seam_ranges_source.json"
TREES = {"L": ["LR", "LS", "RX", "SY"], "R": ["RS", "SX", "LX", "LY"]}
EPS = Q(1, 10**7)
UNIT = 10**11


@dataclass(frozen=True)
class Box:
    lo: Q
    hi: Q

    @staticmethod
    def around(lo, hi):
        return Box(Q(int(lo * UNIT // 1), UNIT), Q(-int(-hi * UNIT // 1), UNIT))

    def __add__(self, b):
        return self.around(self.lo + b.lo, self.hi + b.hi)

    def __sub__(self, b):
        return self.around(self.lo - b.hi, self.hi - b.lo)

    def __mul__(self, b):
        w = [x * y for x in (self.lo, self.hi) for y in (b.lo, b.hi)]
        return self.around(min(w), max(w))

    def __truediv__(self, b):
        assert b.lo > 0
        return self * Box(1 / b.hi, 1 / b.lo)

    def root(self):
        return Box(flight.root(self.lo), flight.root(self.hi) + Q(1, flight.SCALE))

    def square(self):
        return Box(
            0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2),
            max(self.lo**2, self.hi**2),
        )

    def export(self):
        return [float(n / flight.SCALE) for n in flight.export((self.lo, self.hi))]

    def meets(self, b):
        return max(self.lo, b.lo) <= min(self.hi, b.hi)


ZERO = Box(Q(0), Q(0))
TWO = Box(Q(2), Q(2))


def scan(data, key):
    vals = data["scans"][key]
    times = [Q(i, 8) for i in data["marks_eighths"]]
    ys = [Q(i, data["digits"]) for i in vals]
    if min(ys) < -EPS or sum(ys) <= len(ys) * EPS:
        raise ValueError("Insufficient response")
    t = sum(x * y for x, y in zip(times, ys, strict=True)) / sum(ys)
    err = EPS * sum(abs(x - t) for x in times) / (sum(ys) - len(ys) * EPS)
    return Box.around(t - err, t + err)


def fit(data, home, read=scan):
    # The second team reads each remaining link in reverse.
    clock = {home: ZERO}
    arms = {}
    for pair in TREES[home]:
        a, b = pair
        f, r = read(data, pair), read(data, b + a)
        if a in clock:
            clock[b] = clock[a] + (f - r) / TWO
        else:
            clock[a] = clock[b] + (r - f) / TWO
        arms[a, b] = arms[b, a] = (f + r) / TWO
    assert len(clock) == 5
    for i, j in combinations("LRSXY", 2):
        if (i, j) in arms or i + j == "XY":
            continue
        if home == "R":
            i, j = j, i
        arms[i, j] = arms[j, i] = read(data, i + j) + clock[i] - clock[j]
    # Orient a frame at each home, starting towards the other.
    a, b = ("L", "R") if home == "L" else ("R", "L")

    def point(k):
        d = arms[a, b]
        x = (d.square() + arms[a, k].square() - arms[b, k].square()) / (TWO * d)
        return x, arms[a, k].square() - x.square()

    s, v2 = point("S")
    v = v2.root()

    def apex(k):
        x, rem = point(k)
        y = (v2 + (x - s).square() + rem - arms["S", k].square()) / (TWO * v)
        return x, y, (rem - y.square()).root()

    x, y, h = apex("X")
    u, w, k = apex("Y")
    # Neither on-axis flight nor an assumed depth enters these intervals.
    flat2 = (x - u).square() + (y - w).square()
    near = (flat2 + (h - k).square()).root()
    far = (flat2 + (h + k).square()).root()
    assert near.hi < far.lo
    return {
        "clock": clock,
        "points": {
            a: (ZERO, ZERO, ZERO),
            b: (arms[a, b], ZERO, ZERO),
            "S": (s, v, ZERO),
            "X": (x, y, h),
            "Y": (u, w, k),
        },
        "choices": [near, far],
        "flat": flat2,
        "volume6": arms[a, b] * v * h,
    }


def judge(data, home, pred):
    d = pred["clock"]["X"] - pred["clock"]["Y"]
    near, far = pred["choices"]
    direct = scan(data, "XY") + d
    reverse = scan(data, "YX") - d
    flip = scan(data, "XYflip") + d
    if not (far.meets(direct) and far.meets(reverse) and near.meets(flip)):
        raise ValueError("The sign or geometry fails a held comparison")
    # In arbitrary Euclidean dimension the residuals above the base
    # triangle make this angle. A value close to -1 rules out an appreciable
    # extra orthogonal component of the fifth setting.
    h, k = (pred["points"][i][2] for i in "XY")
    cosine = (h.square() + k.square() + pred["flat"] - direct.square()) / (TWO * h * k)
    assert -1 <= cosine.hi < 0
    upper = (k * Box(Q(0), 1 - cosine.hi**2).root()).hi
    return {
        "clock_leads": {i: x.export() for i, x in pred["clock"].items()},
        "points_before_sign": {
            i: [x.export() for x in v] for i, v in pred["points"].items()
        },
        "six_times_tetrahedron_volume": pred["volume6"].export(),
        "two_held_predictions": [near.export(), far.export()],
        "direct_reverse_flip": [x.export() for x in [direct, reverse, flip]],
        "cosine_upper": cosine.export()[1],
        "extra_component_upper": float(-((-upper * 10**7) // 1) / 10**7),
    }


def make():
    data = json.loads(INPUT.read_bytes())
    out = {home: judge(data, home, fit(data, home)) for home in TREES}
    return {
        "input_sha256": digest(INPUT),
        "error_per_mean": str(EPS),
        "domain": "Calibrated free scalar filters. Unknown local clock leads. X positive and Y negative on the direct comparison.",
        "trees": TREES,
        "reports": out,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
