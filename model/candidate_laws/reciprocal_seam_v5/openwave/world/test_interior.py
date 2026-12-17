"""Replay the complete opening. Predict a sign-sensitive hit from a separate calibration."""

import json
from math import pi

import pytest

from ..action import strict_price
from . import interior


def test_record_law_and_hidden_controls():
    r = interior.report()
    saved = json.loads(interior.OUT.read_bytes())
    current = r.pop("release")
    assert current == pytest.approx(saved.pop("release"), abs=1e-13, rel=0)
    assert r == saved
    assert r["all"] == {"records": 126, "masses": [8192, 8192]}
    assert r["guard"] == {"records": 48, "masses": [3072, 1024]}
    assert r["three_load_words"] == 6 and r["early_ambiguous"] == [2048, 2048]
    assert r["births"] == [3072, 2048]
    assert current["branches"] == 386
    assert abs(current["strict_mass"] - sum(r["births"]) / 16384) < 1e-13


def test_held_sign_from_independent_rates():
    saved = json.loads(interior.OUT.read_bytes())
    release = saved["release"]
    cal = json.loads(strict_price.OUT.read_bytes())["calibration"]
    g, chi = strict_price.decode(cal["sharp"], cal["strict"])
    d = 9 * chi / 2
    jump = strict_price.jump(g, chi, 9)
    delta = release["first_after_strict"] - release["first_after_copy"]
    assert abs(release["first_after_copy"] - 0.5) < 1e-13
    assert abs(delta - d * jump / g) < 1e-13
    observed = release["strict_mass"] * delta
    assert abs(observed - 0.008284314468) < 1e-12
    assert abs(g * g * observed / (d * jump) - 5 * pi / 64) < 1e-12
