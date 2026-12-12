"""One chain of positive filters, two triangular comparisons, no reset."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import sqrt
from itertools import product

import numpy as np

from . import read as t

# Index 0 is an additional late anchor. The other indices increase in time.
WEIGHTS = [Q(1, 64)] + [Q(1, 64) + Q(1, 2 * j) for j in range(1, 14)]
BANDS = [(1, 4, 5, 7), (7, 10, 11, 13)]
GRID = [(j, j + 1, j + 2, 0) for j in range(1, 12)]
AXES = [s * u for u in t.ball.PAULI for s in (1, -1)]
f = t.pulse.frequency


def check_contact(idx):
    a, b, c, d = [WEIGHTS[i] for i in idx]
    assert a > b > c > d > 0 and 2 * (a - b) * (c - d) == (a - c) * (b - d)
    count = 0
    for i, j in product(range(6), repeat=2):
        if i // 2 == j // 2:
            continue
        first = (float(a + c) * t.UNIT + float(a - c) * AXES[i]) / 4
        second = (float(b + d) * t.UNIT + float(b - d) * AXES[j]) / 4
        loss = np.linalg.eigvalsh(first - second)
        t.near(loss[0], 0)
        assert loss[1] > 0
        # The registered double visits attain the proposed three distinct cuts.
        g = t.leg(sqrt(float(a)) * t.HOME, first / first.trace().real)
        t.near(t.ball.marginal(g), first)
        g = t.leg(g, second / second.trace().real)
        t.near(t.ball.marginal(g), second)
        g = t.leg(g, t.UNIT / 2)
        t.near(t.ball.marginal(g), float(d) * t.UNIT / 2)
        count += 1
    return dict(indices=list(idx), boundary=count)


def angle_ratios(a, b, c, d):
    def half(x, y):
        return (sqrt(x) - sqrt(y)) / (sqrt(x) + sqrt(y))

    return -half(a, c) * half(b, d)


def control():
    r = (25 - 3 * sqrt(41)) / 64
    run = np.array([1, 4 * r, 1 / 4, r])
    # Alter the two half radii to 1/2 and 2/9 while preserving perpendicularity.
    j = 121 / 49
    z = min(np.roots([j, -1 - j / 9 - 4 * (j - 1) / 9, 1 / 9]))
    target = [1, j * z, 1 / 9, z]
    a, b, c = np.linalg.solve(
        [[x, 1, -x * y] for x, y in zip(run[:3], target[:3], strict=True)], target[:3]
    )
    assert a > b > 0 and -1 < c < 0

    def shift(x):
        return (a * x + b) / (1 + c * x)

    t.near(shift(run), target)
    before = angle_ratios(*run)
    first = angle_ratios(*shift(run))
    second = angle_ratios(*shift(run * r))
    t.near(first, before)
    assert abs(second - before) > 0.05
    return dict(
        a=f(a), b=f(b), c=f(c), first=f(first), repeat=f(second), required=f(before)
    )


def read():
    src = t.HERE / "record.json"
    record = json.loads(src.read_bytes())
    assert t.ball.path(None)["manifests"] == record["manifests"]
    g = t.pulse.step.rec.START
    g = g @ (sqrt(2) * g.conj().T)
    for frame in (t.UNIT, t.X):
        g = t.follow(g, frame, 2 * np.arccos(float(WEIGHTS[1]) ** 0.25))
    t.near(t.weight(g), float(WEIGHTS[1]))
    rows = []
    rotation = t.joint(g)
    for band in BANDS:
        a, b, c, d = [float(WEIGHTS[i]) for i in band]
        t.near(t.weight(g), a)
        cuts = [
            ((a + c) * t.UNIT + (a - c) * t.X) / 4,
            ((b + d) * t.UNIT + (b - d) * t.Y) / 4,
            d * t.UNIT / 2,
        ]
        for home in cuts:
            g = t.leg(g, home / home.trace().real)
            t.near(t.ball.marginal(g), home)
        new = t.joint(g)
        delta = new @ rotation.T
        rotation = new
        half = angle_ratios(a, b, c, d)
        t.near(delta[1, 0] / (1 + delta[0, 0]), half)
        t.near(delta[2, 2], 1)
        rows.append(
            dict(
                indices=list(band),
                kept=f(t.weight(g)),
                returned_x=f(rotation[0, 0]),
                returned_y=f(rotation[1, 0]),
                relative_y=f(delta[1, 0]),
                half_angle_tangent=f(half),
            )
        )
    return dict(
        release=record["release"],
        manifests=record["manifests"],
        sites=record["sites"],
        input_sha256=sha256(src.read_bytes()).hexdigest(),
        weights=list(map(str, WEIGHTS)),
        quartets=[check_contact(q) for q in GRID + BANDS],
        circuits=rows,
        control=control(),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
