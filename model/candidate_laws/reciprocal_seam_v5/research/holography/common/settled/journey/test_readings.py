"""Record-level checks for the neutral journey and its field correction."""

import itertools
import json
from fractions import Fraction as F
from math import log

import numpy as np

from . import clock as c
from . import distance as d
from . import electric as e


def saved(name):
    return json.loads((c.HERE / (name + ".json")).read_text())


def plain(v):
    """A record in the types that its stored JSON form returns."""
    if isinstance(v, dict):
        return {str(k): plain(x) for k, x in v.items()}
    if isinstance(v, (tuple, list)):
        return [plain(x) for x in v]
    return v.item() if isinstance(v, np.generic) else v


def agree(a, b):
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(agree(v, b[k]) for k, v in a.items())
    if isinstance(a, list):
        return len(a) == len(b) and all(map(agree, a, b))
    if isinstance(a, float):
        return abs(a - b) < 2e-11
    return a == b


def assert_same(a, b):
    """Numbers to 2e-11, all else exactly. A mismatch reports the two whole records."""
    a = plain(a)
    if not agree(a, b):
        assert a == b


def test_zero_line():
    res = {**c.compare(), "sample": c.sample()}
    assert_same(res, saved("clock"))
    assert res["caps_maximum_mean_loss"]["1024"] < 1e-25
    for key, v in res["sample"]["out"].items():
        ends, k = key.split("@")
        a, b = map(int, ends.split("-"))
        m = c.unit(int(k), a, b)
        N = res["sample"]["trials"]
        for name, ref in (("birth", "birth"), ("all", "full")):
            mu = v[name] / N
            sigma = (v[name + "_sq"] / N - mu**2) ** 0.5
            assert abs(mu - float(m[ref])) <= 5 * sigma / np.sqrt(N) + 1e-12
        assert abs(float(m["exit_chance"]) - v["no_return"] / N) < 0.01


def test_nested():
    for w in itertools.product((0, 1), repeat=8):
        for k in (5, 7):
            values = {}
            for width in range(1, 11):
                for a in range(11 - width):
                    b = a + width
                    v, t, y = c.read(w, k, a, b, 4)
                    assert len(v) == 4 and len(t) + len(y) == 4
                    values[a, b] = len(t)
                    if width > 1:
                        assert max(values[a + 1, b], values[a, b - 1]) <= len(t)


def test_full_charge():
    data = e.table()
    assert_same(data, saved("electric"))
    assert data["worst_bias_nats"] < 1.824e-7
    # Empirical electric displacement is significant even with a finite
    # horizon and the maximal loss from the binary entropy ceiling.
    de = data["cuts"]["2-10"]["nats"]
    assert F(925, 1000) ** 256 / (F(38, 100) * F(75, 1000)) < F(1, 10**7)
    assert de - (261 * 1.824e-7 + 1e-7) > 0.000308
    assert (
        max(v["birth"] for row in data["cuts"].values() for v in row["arms"].values())
        < 4.01
    )
    # Fixed walls reflected only after detection. The survey start does not
    # involve an edge to the additional exterior 4 or the stationary double.
    for n in (1, 3, 5, 7, 9):
        p, _ = e.rate(n)
        assert abs(2 * p / e.DEN - 1) < 0.00061


def test_independent_distance():
    data = d.table()
    assert_same(data, saved("distance"))
    full = saved("electric")["cuts"]
    for f, v in data["inputs"].items():
        assert v["worst_raw_error"] > 0.00005
        for name, r in v["trials"].items():
            a, b, k = map(int, name.replace("@", "-").split("-"))
            if f == 4:
                assert (
                    abs(r["visits"] - full[f"{a}-{b}"]["arms"][str(k)]["birth"]) < 2e-9
                )
            u, w = k - a, b - k
            L, M, R = r["electric_drift"]
            assert (
                abs(
                    (r["visits"] - 2 * u * w / (u + w)) / 2
                    - (w * L + (w - u) * M / 2 - u * R) / (u + w)
                )
                < 2e-11
            )
    assert all(abs(z) > 1.9e-6 for z in data["inputs"][4]["opposite_corners"])
    assert (
        abs(
            data["inputs"][0]["trials"]["2-10@5"]["visits"]
            - data["inputs"][0]["trials"]["2-10@7"]["visits"]
        )
        < 1e-12
    )


def test_simple_cut():
    for cut, sign in [("4-6", -1), ("6-8", 1)]:
        row = saved("clock")["cuts"][cut]
        assert all(
            abs(z - sign * log(2)) < 1e-15 for z in row["entropy_slopes_nats"].values()
        )
    data = saved("clock")["cuts"]
    for setting in ("birth_alone", "given_ordinary", "at_exit"):
        assert data["3-9"]["entropy_slopes_nats"][setting] == 0
    assert (
        abs(data["4-10"]["entropy_slopes_nats"]["given_ordinary"] - 4 * log(2) / 3)
        < 1e-13
    )
