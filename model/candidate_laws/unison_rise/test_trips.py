"""Geometry, control replays and recorded Rise timing checks."""

import json

import numpy as np
import pytest

from ..unison.round_screen import series
from . import trips


def test_geometric_prediction():
    # Unequal send spacing. Neither origin nor angular distance given to the reader.
    d, scale = 0.175, 1.7
    eta = np.array([0.4, 0.75, 1.4, 1.73, 2.45])
    t = np.log(scale * np.tan((eta[:, None] + d * np.arange(3)) / 2))
    a, b = trips.coefficients(t[:2])
    assert np.arctan(np.sqrt(a * b)) == pytest.approx(d)
    for launch, mid, end in t[2:]:
        assert trips.ds(launch, a, b) == pytest.approx(end)
        assert trips.ds(launch, a, b, half=True) == pytest.approx(mid)
    assert trips.ds(10, a, b) is None
    assert trips.ds(0, a, -b) is None


def test_control_listeners():
    data = json.loads(trips.DATA.read_text())
    for name, controls in data["truncated"].items():
        base = data["records"][name]
        assert [r["budget"] for r in controls] == list(range(5))
        for n, r in enumerate(controls):
            assert r["allocation"] == base["allocation"]
            assert r["lab_sha256"] == base["lab_sha256"]
            assert r["home_reads_prefix"]
            assert r["detection"]["tx"]["hits"] == base["detection"]["tx"]["hits"][:n]
            for key, trace in r["detection"].items():
                listener = series.Listen(key, trace["threshold"])
                for x in trace["input"]:
                    listener.accept(x)
                assert listener.crossings == trace["hits"]
                assert listener.samples == trace["residual"]
        assert len(controls[0]["detection"]["rx"]["hits"]) > 5
    for rec in data["records"]["quiet"]["detection"].values():
        assert not rec["hits"] and not rec["launch"]


@pytest.mark.parametrize("name", ["rise", "late", "vacuum", "horizon"])
def test_delivery(name):
    row = trips.assess(name)
    assert row == json.loads(trips.DATA.read_text())["records"][name]
    assert row["held_count_error"] == [0] * 3
    assert row["lag"] == 6
    q = row["clocks"]["pooled"]
    assert q["constant_excluded"] and max(q["duration_error95"]) < 0.012
    rms = q["rms"]
    assert rms["probe"] < rms["ds"] < min(rms["constant"], rms["affine"])


def test_controls_and_timing_limits():
    records = json.loads(trips.DATA.read_text())["records"]
    assert not any(records["early"]["complete"])
    assert sum(records["turn"]["complete"]) == 3
    assert sum(records["outward"]["complete"]) == 2
    for name in ("frozen", "equilibrium"):
        c = records[name]["clocks"]["pooled"]
        assert not c["constant_excluded"]
        assert c["rms"]["constant"] < c["rms"]["ds"]
    local = records["late"]["clocks"]["relay"]["rms"]
    assert local["ds"] > local["affine"]
