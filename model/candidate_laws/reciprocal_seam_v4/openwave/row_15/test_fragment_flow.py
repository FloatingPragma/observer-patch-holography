"""An integer check of the rotating phase cuts, including all interval centres."""

import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import fragment_flow as f

DATA = json.loads(Path(f.__file__).with_suffix(".json").read_bytes())
Q = 2**46
ID = Q * np.eye(30, dtype=np.int64)
PI = 221069929750889


def mul(x, y):
    """Exact floor of x@y divided by Q, split into two base-2^23 limbs."""
    for a in (x, y):
        assert 1 <= len(a) <= 90 and a.shape == (len(a), len(a)) and a.dtype == np.int64
        limit = 64 if len(a) <= 30 else 32
        assert a.min() >= -limit * Q and a.max() <= limit * Q
    a, b = x >> 23, y >> 23
    c, d = x & (2**23 - 1), y & (2**23 - 1)
    return a @ b + ((a @ d + c @ b + ((c @ d) >> 23)) >> 23)


def dot(x, y):
    a, b = x
    c, d = y
    return mul(a, c) - mul(b, d), mul(a, d) + mul(b, c)


def turn(h):
    identity = Q * np.eye(len(h), dtype=np.int64)
    x, y = identity, np.zeros_like(identity)
    for j in range(32, 0, -1):
        x, y = identity + mul(h, y) // j, (-mul(h, x)) // j
    return x, y


def small(x, y):
    for a, b in zip(x, y, strict=True):
        assert np.max(abs(a - b)) < 1000


def certify(h, left, right):
    mid = (left + right) / 2
    q, v, _ = f.sample(h, mid)
    rate = int(mid * Q)
    assert rate / Q == mid
    steps = [
        mul(np.diag(np.full(30, rate)), Q * h[0] // 108 + PI * a // 4) for a in h[1:]
    ]

    def grid(x):
        return np.rint(x * Q).astype(np.int64)

    q = grid(q)
    assert min(q) >= 0 and max(q) < 9 * Q
    assert abs(sum(a.trace() for a in steps) - q.sum()) < Q // 10**8
    assert 2 * PI - np.ptp(q) > 16 * int((right - left) * Q) + Q // 500000
    start = grid(v.real), grid(v.imag)
    small(dot((start[0].T, -start[1].T), start), (ID, np.zeros_like(ID)))
    x = start
    for h0 in steps:
        x = dot(turn(h0), x)
    angles = q - 2 * PI * (q > PI)
    assert abs(angles).max() < 4 * Q
    small(x, dot(start, turn(np.diag(angles))))
    return q


def test_coverage():
    check(f.read(), DATA)
    assert 30 * (64 * 2**23) ** 2 < 2**63
    assert 90 * (32 * 2**23) ** 2 < 2**63
    assert (
        3141592653589793238 * Q // 10**18 <= PI <= 3141592653589793239 * Q // 10**18 + 1
    )
    phases = []
    for ((s, t), v, h), record in zip(f.blocks(), DATA["sections"], strict=True):
        assert (s, t) == (record["reflection"], record["neutral"])
        layers = f.layers(h)
        for left, order in ((True, [0, 1, 2, 3]), (False, [2, 1, 0, 3])):
            actual = np.stack(list(f.c.visits(left)))
            np.testing.assert_allclose(
                actual @ v, v @ layers[order], atol=1e-14, rtol=0
            )
        curr = 0
        for a, b, _ in f.cover(h):
            assert a == curr and a < b
            certify(h, a, b)
            curr = b
        assert curr == 1
        q = certify(h, 1, 1)
        phases.extend(q % (2 * PI))
        y = q / Q
        assert min(y) > 1.73668
        assert max(y) - min(y) < 2 * np.pi
        assert abs(min(y) - record["minimum"]) < 1e-11
    assert 3.47336 < 2 * DATA["sections"][0]["minimum"] < 3.47337
    angles = sorted(phases)
    assert min(np.diff([*angles, angles[0] + 2 * PI])) > Q // 1500
    assert DATA["nonzero_middle"]["wait"] < 1e-20
    assert DATA["nonzero_middle"]["joined"] > 0.3316


def test_count_comparison():
    changes = [item for r in DATA["sections"] for item in r["changed_lines"]]
    assert changes == [[28, 1], [30, -1], [33, 1], [35, -1], [31, 1], [36, -1]]
    for r in DATA["sections"]:
        assert sum(delta for _, delta in r["changed_lines"]) == 0
    ref = json.loads(Path(f.c.__file__).with_suffix(".json").read_bytes())
    for side in ("left", "right"):
        row = ref[side]
        assert np.argmax(row["history"][30]) == 1
        assert row["duration"][30] / ref["unit"] == 7.76150992
    short = 2 * DATA["sections"][0]["minimum"]
    assert 16.03973 < short + 4 * np.pi < 16.03974
