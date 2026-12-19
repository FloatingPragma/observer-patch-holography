"""Checks of the second source, isolated targets and the nine fixed clocks."""

from hashlib import sha256
from itertools import combinations
import json
from math import fsum, hypot, log, sqrt
from statistics import NormalDist

import numpy as np
import pytest
from scipy.special import gammainc, gammaincc

from .. import records
from ..cycles import paths
from . import aging, drive, front

RULES = (
    "time",
    "steps",
    "arc",
    "chord",
    "steps_free",
    "arc_free",
    "chord_free",
    "steps_calendar",
    "arc_calendar",
)
ALPHA = 0.01 / (5 * 36)
PLAN = "7d6d6b5aa359e79c0544a925e9ab0bf6f881a88b094b27ad341a6d41e1864f09"
FITS = "d3742aa4a05a3ae1fe4496d4ecdc297a2771e537f795b20ae7f2846dadf7cb37"


def test_fixed_clocks(monkeypatch):
    def fail(*args, **kwargs):
        raise AssertionError("refitted a curve on second emissions")

    monkeypatch.setattr(front, "learn", fail)
    monkeypatch.setattr(front, "minimize", fail)
    params = json.loads((aging.HERE / "front.json").read_bytes())["loop"]["fits"]
    r = np.array([0.0, 0.8, 1.4, 3.1])
    d = dict(time=0 * r, arc=r, steps=np.floor(8 * r) / 10, chord=2 * np.sin(r / 2))
    h = np.arange(33, 65)[:, None]
    at_two = aging.curves(d, 2, params)
    for s in (2, *range(34, 47)):
        rates = aging.curves(d, s, params)
        assert tuple(rates) == RULES
        for key, actual in rates.items():
            amp, offset, slope, width, eta = params[key.replace("_calendar", "_free")]
            distance = d[key.split("_")[0]]
            start = s if key.endswith("_calendar") else 2

            def clock(t, coeff=eta):
                return t + coeff * (t - 2) ** 2 / 128

            elapsed = clock(start + h) - clock(start)
            value = amp / (1 + np.exp((offset + slope * distance - elapsed) / width))
            np.testing.assert_allclose(actual, value.repeat(4, axis=1), rtol=2e-13)
            assert np.all(np.diff(actual, axis=0) > 0)
        for model in ("steps", "arc"):
            relative, continued = rates[model + "_free"], rates[model + "_calendar"]
            if s == 2:
                np.testing.assert_array_equal(relative, continued)
            else:
                assert np.all(continued < relative)
                assert np.all(relative == at_two[model + "_free"])
        if s != 2:
            with pytest.raises(ValueError, match="nonmonotone"):
                aging.arrival(s, params["chord_free"][-1], True)


def test_isolate_later_emission(monkeypatch):
    # Use one bundled L2 delivery solely to test extraction and forecast timing.
    name = "shuttle/L2-119093/quiet"
    pin = json.loads((records.ROOT / "manifest.json").read_bytes())["cases"][name]
    info, tape, _, _ = records.receive(records.ROOT, name, pin)
    _, left, right, u, v, x = paths.arrangements(info, tape["lab"])
    eligible = (left == 2) & (right == 2) & ((u + v) % 2 == 1) & (x != u)
    t, edge = np.argwhere(eligible[33:46])[0] + [34, 0]
    assert (t, edge) == (34, 50)
    monkeypatch.setattr(aging.surveys, "open_survey", lambda *_: (info, tape, "L2"))
    src, y, meta = aging.extract(None, 0)
    assert meta["label"] == t and meta["edge"] == edge
    assert set(src[0]) == {"level", "faces", "neighbors", "partners", "ballots"}
    np.testing.assert_array_equal(src[1], tape["lo"][0] - tape["hi"][0])
    np.testing.assert_array_equal(src[2], (x - u)[:97])
    # Last training label 66. Scored readings 67 through 98 inclusive.
    np.testing.assert_array_equal(y, tape["rate"][66:98])
    tape["rate"][:] = np.nan
    tape["lo"][1:] = tape["hi"][1:] = tape["close"][:] = np.nan
    clean, altered, meta2 = aging.extract(None, 0)
    assert np.isnan(altered).all() and np.isfinite(y).all()
    assert meta2 == meta and src[0] == clean[0]
    for i in (1, 2):
        np.testing.assert_array_equal(src[i], clean[i])

    def spy(inputs, independent, start, stop, *, drives):
        assert (start, stop) == (34, 98)
        assert set(drives) == {"recorded", "omit"}
        expected = np.zeros_like(src[2])
        expected[33, 50] = -1
        np.testing.assert_array_equal(drives["recorded"], src[2])
        np.testing.assert_array_equal(drives["recorded"] - drives["omit"], expected)
        labels = np.arange(start + 1, stop + 1)[:, None, None]
        return {k: (None, labels) for k in drives}

    monkeypatch.setattr(drive, "forecasts", spy)
    for result in aging.predict(clean, t, False).values():
        np.testing.assert_array_equal(result[:, 0], np.arange(67, 99))
    info["passes"] = 97
    assert aging.extract(None, 0) is None


def test_pairwise_uncertainty():
    assert aging.ALPHA == ALPHA
    rng = np.random.default_rng(2706)
    a, b, y = rng.normal(size=(3, 11, 7))
    check = aging.interval(a, b, y)
    power = y * y - 3
    gap = np.mean((power - b) ** 2 - (power - a) ** 2)
    w = (a - b).ravel()
    limit = max(abs(w))
    z = -NormalDist().inv_cdf(ALPHA / 2)
    upper = hypot(*(w * y.ravel())) + sqrt(3) * z * limit
    variance = 18 * fsum(x * x for x in w) + 12 * upper**2
    cost = log(4 / ALPHA)
    width = (sqrt(8 * variance * cost) + 12 * limit * cost) / len(w)
    assert check["gap"] == pytest.approx(gap, abs=1e-13)
    assert check["width"] == pytest.approx(width, rel=1e-13)
    assert aging.interval(a, a, y) == dict(gap=0, width=0, result=0)
    high = np.full((32, 1024), 15.0)
    low = np.zeros_like(high)
    for value, sign in ((high, 1), (low, -1), (high / 2, 0)):
        delta = np.sqrt(value + 3)
        assert aging.interval(high, low, delta)["result"] == sign
        assert aging.interval(low, high, delta)["result"] == -sign


def test_five_second_emissions():
    folder = aging.HERE
    audit = json.loads((folder / "aging.json").read_bytes())
    assert (
        audit["plan"]
        == PLAN
        == sha256((folder / "AGING_PLAN.md").read_bytes()).hexdigest()
    )
    assert (
        audit["curves"]
        == FITS
        == sha256((folder / "front.json").read_bytes()).hexdigest()
    )
    assert audit["alpha"] == ALPHA
    detect = 0.01 / (5 * 2 * 3)
    threshold = -NormalDist().inv_cdf(detect / 2)
    assert aging.DETECT == detect
    assert audit["threshold"] == pytest.approx(threshold, abs=1e-13)
    old = json.loads((folder / "early.json").read_bytes())["histories"]
    old["1130007"] = json.loads((folder / "fresh.json").read_bytes())
    # Signs for all comparisons in RULES order. A plus favours the first curve.
    expected = {
        "717002": (223, "-00-00++00000++0000++000++00++0++++0"),
        "818010": (51, "0000000000000++0000++000++00++0++++0"),
        "919006": (716, "------++00000++0000++000++00++0++++0"),
        "1020040": (131, "------++00000++0000++000++00++0+++++"),
        "1130007": (179, "------0+00000++0000++000++00++0++++0"),
    }
    assert audit["histories"].keys() == expected.keys()
    for name, row in audit["histories"].items():
        edge, signs = expected[name]
        assert row["manifest"] == old[name]["manifest"]
        assert row["contrast"] == old[name]["contrast"]
        assert old[name]["label"] == 2 and row["label"] == 34
        assert row["edge"] == edge
        u, v, x, y = row["loads"]
        assert (u + v) % 2 == 1 and (x, y) == (v, u)
        assert row["compatible"] and set(row["gap"]) == {"recorded", "omit"}
        assert max(row["gap"].values()) < 0.1
        for key in ("native", "independent"):
            scores = row[key]
            strength, z, omitted = scores["tests"]["omit"]
            half_count = 32 * 642 * 4 // 2
            tail = 2 * min(
                fn(half_count, scores["power"] / 2) for fn in (gammainc, gammaincc)
            )
            assert scores["tail"] == pytest.approx(tail, abs=1e-12)
            assert tail >= detect and abs(z) <= threshold
            assert omitted == pytest.approx(strength + z, abs=1.0e-12)
            assert omitted > threshold
        assert tuple(row["loss"]) == RULES
        for (a, b), comparison, sign in zip(
            combinations(RULES, 2), row["comparisons"], signs, strict=True
        ):
            assert (comparison["a"], comparison["b"]) == (a, b)
            gap = row["loss"][b] - row["loss"][a]
            width = comparison["width"]
            assert comparison["gap"] == pytest.approx(gap, abs=1.0e-12)
            assert width > 0
            assert comparison["result"] == int(gap > width) - int(gap < -width)
            assert comparison["result"] == {"+": 1, "-": -1, "0": 0}[sign]
