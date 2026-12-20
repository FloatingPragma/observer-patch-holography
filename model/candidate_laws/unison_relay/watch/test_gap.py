"""Run this file explicitly with pytest. All archive paths are read-only."""

from itertools import product
import json
from math import log

import numpy as np
import pytest

from ...unison_reply import front
from ..echo.test_echo import compare
from . import gap, gap_audit


def test_saved_scores():
    data = gap.report()
    compare(data, json.loads(gap_audit.SAVED.read_bytes()))
    for name, panel in data.items():
        assert len(panel["rows"]) == 96
        for row in panel["rows"]:
            assert row["reset"] == row["first"] + 13
            assert row["read"] - row["reset"] == row["turns"]
            assert row["turns"] in ((82, 84) if name == "interval" else (82, 83, 84))
        a = panel["sites"]["1"]
        assert a["all"]["models"]["stopped"]["gain"] > 5
        assert a["all"]["models"]["fewer"]["gain"] == pytest.approx(
            -3.488113241 if name == "interval" else 6.349, abs=0.001
        )
        assert panel["sites"]["11"]["all"]["models"]["fewer"]["gain"] > 3.6


def test_prefix_and_censoring():
    _, (i, t, h) = next(gap.interval_runs.load())
    words = front._words(i)
    for row in gap.predictions(i, t):
        home = row["home"]
        b = row["read"]
        np.testing.assert_array_equal(gap.active(words[:b]), h[:b] != 0)
        assert np.flatnonzero(h[:b, home + 1])[-1] + 1 == row["reset"]
        # Suffix corruption must not affect where the read is identified.
        prefix = words.copy()
        prefix[b:] = 80
        assert gap.end(prefix, home) == b
        with pytest.raises(ValueError, match="absent"):
            gap.end(words[: b - 1], home)
        args = [prefix, t["lab"], (t["lo"] - t["hi"]) / np.sqrt(12)]
        chart = {k: i[k] for k in ("level", "faces", "neighbors", "partners")}
        compare(gap.predict(home, chart, *(a[:b] for a in args)), row)
        with pytest.raises(ValueError, match="prefix"):
            gap.predict(home, chart, *args)


def test_power_bounds_by_enumeration():
    rows = json.loads(gap_audit.SAVED.read_bytes())["interval"]["rows"][0:14:2]
    win = tail = 0.0
    x = -0.1
    for bits in product((1, 0), repeat=len(rows)):
        mass, score = 1.0, 0.0
        for sign, row in zip(bits, rows, strict=True):
            p, q = (row["plus"][k] for k in ("nominal", "fewer"))
            if not sign:
                p, q = 1 - p, 1 - q
            mass *= p
            score += log(p / q)
        win += mass * (score > 0)
        tail += mass * (score <= x)
    bounds = gap.power(rows, "fewer", x)
    for value, (lo, hi) in zip((win, tail), bounds.values(), strict=True):
        assert lo - 1e-12 <= value <= hi + 1e-12
