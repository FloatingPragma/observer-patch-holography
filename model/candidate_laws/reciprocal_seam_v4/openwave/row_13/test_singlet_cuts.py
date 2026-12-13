"""All-cut support, frequency margins and repeated projection checks."""

import json
from pathlib import Path
from math import sqrt

import numpy as np

from . import singlet_cuts as a

DATA = json.loads(Path(a.__file__).with_suffix(".json").read_bytes())
ERR = 0.00002
# ceil arbitrary splits, ceil vacancy splits, floor no split and tag,
# floor its excess over half the layout, floor no gap and tag.
LIMITS = dict(
    N=(0.362, 0.033, 0.370, 0.156, 0.534), P=(0.408, 0.028, 0.172, 0.069, 0.278)
)


def test_native():
    a.verify(a.read(), DATA)


def matrix(v):
    i, j, x, y = np.array(v) / a.s.UNIT
    z = x - (i + j) / 2 - 1j * (y - (i + j) / 2)
    return np.array([[i, z], [z.conjugate(), j]])


def test_signatures():
    for name, (hi, b, t, excess, safe) in LIMITS.items():
        assert (1 - hi) * (1 - 2 * hi) ** 2 > {"N": 0.048, "P": 0.020}[name]
        for stop in DATA[name]["stops"]:
            r = {k: matrix(v) for k, v in stop.items()}
            assert np.linalg.eigvalsh(r["split"])[-1] + ERR < hi
            assert np.linalg.eigvalsh(r["gap"])[-1] + ERR < b
            assert np.linalg.eigvalsh(r["full_tag"])[0] - ERR > t
            assert (
                np.linalg.eigvalsh(r["full_tag"] - 0.5 * r["full_layout"])[0]
                - 1.5 * ERR
                > excess
            )
            assert np.linalg.eigvalsh(r["gap_safe_tag"])[0] - ERR > safe
            assert np.linalg.eigvalsh(r["rank_only"])[-1] + ERR < 0.031
        assert (
            np.linalg.eigvalsh(matrix(DATA[name]["four_then_tag"]))[0] - ERR
            > {"N": 0.519, "P": 0.271}[name]
        )


def test_all_occupied_cuts_and_fooling_word():
    # The determinant projector is the common minus eigenspace on the
    # adjacent exchanges within each triple.
    g = a.s.Guide()
    h = sum(np.eye(5) + g.signs[i] for i in [0, 1, 3, 4])
    assert np.linalg.norm(h @ g.det) < 1e-11 and np.linalg.eigvalsh(h)[1] > 0.1
    even = np.eye(5)
    for i in [0, 2, 4]:
        even = even @ (np.eye(5) + g.signs[i]) / 2
    ray = np.linalg.eigh(even)[1][:, -1]
    assert np.linalg.norm(even @ ray - ray) < 1e-11 and abs(g.det @ ray) < 1e-11
    old = g.data[0]
    for w, word in [
        (old, "U0CCLCCLCC"),
        (a.c.layouts()[0], "U0CCLCCUCC"),
    ]:
        marked = np.repeat(w, (w[0] == 4).sum(), axis=0)
        marked[np.arange(len(marked)), np.where(w == 4)[1]] = 0
        edge, layout, tail, triple = a.masks(marked)
        example = np.array([{"U": 4, "0": 0, "C": 1, "L": 5}[k] for k in word])
        ix = np.flatnonzero((marked == example).all(1)).item()
        assert layout[ix] and tail[ix] and not edge[ix]
        for i, row in enumerate(marked):
            possible = set()
            for k in range(1, 10):
                if row[:k].any() and row[k:].any():
                    possible.add(int((row[:k] == 1).sum()))
            assert 3 in possible
            assert (not edge[i]) == bool({0, 6} & possible)
            hole = int(np.where(row == 0)[0][0])
            if hole in [0, 9]:
                assert not tail[i] and not triple[i]
            else:
                count = (row[:hole] == 1).sum()
                assert tail[i] == (count in (0, 6))
                assert triple[i] == (count == 3)


def test_prices_and_repetition():
    mobile = json.loads(Path(a.c.__file__).with_suffix(".json").read_bytes())
    base = json.loads(Path(a.s.__file__).with_name("steady_floor.json").read_bytes())
    for name, source, f1, f3, mean, min_split, min_gap, max_gap, twenty, four in [
        ("N", base["duration"], 3.005, 3.852, 3.069, 3.545, 3.824, 0.199, 0.041, 0.157),
        ("P", mobile["prices"], 3.123, 3.218, 3.206, 3.179, 3.215, 0.963, 0.079, 0.039),
    ]:
        low, second, third = np.array(source[:3]) / a.s.UNIT
        assert low - 0.0001 > f1 and third - 0.0001 > f3 and second + 0.0001 < mean
        hi, b, _, _, safe = LIMITS[name]
        assert f3 - (f3 - f1) * hi > min_split
        assert f3 - (f3 - f1) * b > min_gap
        p = (f3 - mean) / (f3 - f1)
        assert p > b and (sqrt(p * b) + sqrt((1 - p) * (1 - b))) ** 2 < max_gap
        for k, t, floor in [(20, 1.0, twenty), (4, safe, four)]:
            d = k * b
            assert d < t
            assert sqrt(t * floor) + sqrt((1 - t + d) * (1 - floor)) < 1
