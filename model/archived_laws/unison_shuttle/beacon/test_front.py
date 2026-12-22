"""Tests for profile fitting, calibrated error bounds and forecast isolation."""

from hashlib import sha256
from itertools import combinations
import json

import numpy as np
import pytest
from scipy.optimize import approx_fprime

from . import front, fresh


def table():
    return json.loads((front.HERE / "front.json").read_bytes())


def test_gradient_and_binning():
    d = np.array([0, 0.2, 0.2001, 1.0, 1.01])
    noise = np.random.default_rng(117).normal(size=(64, 5))
    param = np.array([0.55, 12, 15, 6, -0.13])
    x = front.aggregate([({"arc": d}, noise)], "arc")
    assert list(x[2]) == [1, 2, 1, 1]
    assert x[0][1] == pytest.approx(0.20005)
    np.testing.assert_allclose(
        x[1][:, 1], (noise[:, 1] ** 2 + noise[:, 2] ** 2) / 2 - 3
    )
    _, grad = front.loss(param, *x)
    approx = approx_fprime(param, lambda t: front.loss(t, *x)[0], 1e-7)
    np.testing.assert_allclose(grad, approx, rtol=5e-5, atol=5e-6)


def test_discrimination_and_flat_control():
    a = np.full(30000, 16.0)
    b = 0 * a
    y = np.sqrt(a + 3)
    assert front.distinguish(a, b, y)["result"] == 1
    assert front.distinguish(b, a, y)["result"] == -1
    assert front.distinguish(b, b, y) == dict(gap=0, width=0, result=0)
    assert front.distinguish(a, b, np.sqrt(a / 2 + 3))["result"] == 0


def test_encoder_is_held_fixed(monkeypatch):
    p = table()["loop"]["fits"]
    r = np.linspace(0, np.pi, 35)
    d = dict(arc=r, chord=2 * np.sin(r / 2), steps=np.round(r * 10) / 10, time=0 * r)
    signal = np.ones((64, len(r)))

    def fail(*a, **k):
        raise AssertionError("trained on the held records")

    monkeypatch.setattr(front, "learn", fail)
    monkeypatch.setattr(front, "minimize", fail)
    result = fresh.fixed((d, signal), p)
    assert len(result["tests"]) == 21
    assert len(result["loss"]) == 7


def check_losses(section):
    assert [(t["a"], t["b"]) for t in section["tests"]] == list(
        combinations(front.RULES, 2)
    )
    for t in section["tests"]:
        a, b = t["a"], t["b"]
        assert t["gap"] == pytest.approx(
            section["loss"][b] - section["loss"][a], abs=1e-12
        )
        assert t["result"] == int(np.sign(t["gap"])) * (abs(t["gap"]) > t["width"])


def test_held_risks():
    d = table()
    assert d["plan"] == sha256((front.HERE / "FRONT_PLAN.md").read_bytes()).hexdigest()
    assert d["alpha"] * 42 == pytest.approx(0.01)
    assert tuple(d["checks"]) == front.SEEDS
    for a, b in d["checks"].values():
        assert a["readings"] == 64 * 1920 and b["readings"] == 64 * 642 * 4
        assert max(a["gap"], b["gap"]) < 0.1
    for m in ("electric", "loop"):
        check_losses(d[m])
        for v in d[m]["tests"]:
            assert v["result"] == (-1 if m == "loop" and v["a"] == "time" else 0)
        for name, theta in d[m]["fits"].items():
            assert -0.95 <= theta[-1] <= 1
            if not name.endswith("free"):
                assert theta[-1] == 0
            if name == "time":
                assert theta[2] == 0
