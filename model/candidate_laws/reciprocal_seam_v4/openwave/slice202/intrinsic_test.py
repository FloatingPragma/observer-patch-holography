"""Independent two-amplitude rotations on all six words and held predictions."""

from collections import Counter
from itertools import permutations
import json

from mpmath.ctx_iv import MPIntervalContext

from model.candidate_laws.reciprocal_seam_v4.openwave.slice202 import (
    intrinsic as detector,
)


iv = MPIntervalContext()
iv.dps = 45
WORDS = tuple(permutations((5, 4, 0)))


def move(w, j):
    x = list(w)
    x[0], x[j] = x[j], x[0]
    return tuple(x)


def turn(v, j, h, b):
    def price(w):
        e = h + 3 * (w[1] == 5)
        f = b + 3 * (w[2] == 5)
        return iv.mpf(e * e + f * f) / 108

    out = {}
    g = iv.pi / 4
    for w in WORDS:
        q = move(w, j)
        d = (price(q) - price(w)) / 2
        r = iv.sqrt(g * g + d * d)
        s = iv.sin(r) / r
        a = g + price(w) + d
        out[w] = iv.mpc(iv.cos(a), -iv.sin(a)) * (
            iv.mpc(iv.cos(r), d * s) * v[w] + iv.mpc(0, g * s) * v[q]
        )
    return out


def lower(u):
    return sum(abs(z) ** 2 for w, z in u.items() if w[2] == 5)


def test_opening():
    saved = json.loads((detector.HERE / "intrinsic.json").read_bytes())
    detector.check(detector.read(), saved)
    assert len(saved["cases"]) == 39
    assert Counter(c["panels"][0] for c in saved["cases"]) == {
        "0,0,0": 14,
        "0,1,0": 15,
        "2,1,0": 10,
    }
    for row in saved["panels"].values():
        h = 0 if row["load_A"] == 2 else -3
        b = row["gate_reference"]
        first = row["birth_first"]
        order = (1, 2, 1) if first else (2, 1, 2)
        for label in ("direct", "booked"):

            def start(initial):
                target = initial if label == "direct" else move(initial, 2)
                return {w: iv.mpc(int(w == target)) for w in WORDS}

            x, y = start((5, 4, 0)), start((4, 5, 0))
            for j, actual in zip(order, row["original"][label], strict=True):
                x, y = turn(x, j, h, b), turn(y, j, h, b)
                p = lower({w: x[w] - y[w] for w in WORDS}) / 2
                mark = (lower(x) + lower(y)) / 2
                assert abs(actual["strict"] - p) < 1e-13
                assert abs(actual["marked"] - mark) < 1e-13
                assert abs(p - mark - actual["contrast"]) < 1e-13
            assert abs(p - mark) > 0.00094
            if h == 0 and label == "direct":
                assert p - mark < -0.0132
            else:
                assert p > mark
    # A missing source/order combination need not have the same sign.
    absent = detector.observe(2, False, 0)
    assert absent["booked"][-1]["contrast"] < -0.011


def test_prices():
    saved = json.loads((detector.HERE / "intrinsic.json").read_bytes())
    g = iv.pi / 4
    for row in saved["panels"].values():
        f = row["gate_reference"]
        for label, field in (("original", f), ("mirrored", -3 - f)):
            gap = iv.mpf(6 * field + 9) / 108
            w = iv.sqrt(g * g + (gap / 2) ** 2)
            p = (g * iv.sin(w) / w) ** 2
            actual = row[label]["isolated"]
            assert abs(actual["sharp"][1] - p) < 1e-14
            assert abs(actual["strict"] - 0.5 - p * gap / (2 * g)) < 1e-14
    eps = iv.mpf(["-0.0001", "0.0001"])
    gaps = []
    for f in (0, -1):
        row = saved["panels"][f"0,0,{f}"]["original"]["isolated"]
        p = iv.mpf(row["sharp"][1]) + eps
        d = iv.mpf(row["strict"]) + eps - 0.5
        ratio = d / p
        gain = iv.sqrt(1 + ratio**2)
        sn = gain * iv.sqrt(p)
        guess = iv.atan2(sn, iv.sqrt(1 - sn**2)) / gain
        assert g in guess
        if f == 0:
            inferred = guess
        gaps.append(2 * guess * ratio)
    chi = (gaps[0] - gaps[1]) / 6
    assert iv.mpf(1) / 108 in chi
    assert abs(chi - iv.mpf(1) / 108) < 0.00012
    w = iv.sqrt(inferred**2 + (15 * chi / 2) ** 2)
    predicted = 0.5 + inferred * 15 * chi / 2 * (iv.sin(w) / w) ** 2
    assert abs(predicted - saved["held"]["registered"]["strict"]) < 0.001
    assert saved["held"]["changed"]["strict"] + eps - predicted > 0.016
    for label, d in (("registered", 5), ("changed", 7)):
        half = iv.mpf(d) / 72
        w = iv.sqrt(g * g + half * half)
        p = 0.5 + g * half * (iv.sin(w) / w) ** 2
        assert abs(p - saved["held"][label]["strict"]) < 1e-14
