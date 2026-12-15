"""Test contiguous coverage, re-originating from records, and an invisible interior."""

import json
from math import pi, sin, sqrt
import numpy as np
import pytest

from . import prefix_test as p


def test_rebased_receipts():
    saved = json.loads(p.OUT.read_bytes())
    fresh = p.report()
    old = json.loads(p.ray.OUT.read_bytes())["bands"]
    clocks = json.loads(p.clock.OUT.read_bytes())["bands"][-2:]
    assert fresh["conditional_receipts"] == saved["conditional_receipts"]
    assert fresh["minimum_blank_flight"] > 0.28
    assert fresh["panels"][0]["v"] == fresh["panels"][1]["u"]
    for new, ref, prior, timing in zip(
        fresh["panels"], saved["panels"], old, clocks, strict=True
    ):
        assert -0.075 + new["blank_time"] < 0.13
        for x, y in zip(new["prefixes"], ref["prefixes"], strict=True):
            assert x["light"] == pytest.approx(x["clock_count"], abs=2e-8)
            assert x["light"] == pytest.approx(y["light"], abs=2e-8)
            if "unit_target" in x:
                assert abs(x["unit_target"] - x["light"]) < 2e-8
                assert x["modified"] == pytest.approx(x["unit_target"] + p.bump(x["r"]))
        u, v = prior["radii"]
        assert timing["radii"] == prior["radii"]
        for kind in ("exterior", "wave"):

            def q(x):
                if x == new["u"]:
                    return 0.0
                return next(
                    r["light"]
                    for r in new["prefixes"]
                    if r["control"] == kind and r["r"] == x
                )

            avg = (q(v) - q(u)) / (v - u)
            for angle in prior["sweeps"]:
                assert abs(avg - angle["geometry"][kind]["inward"]) < 5e-7
            if kind == "exterior":
                for source in timing["localized"]:
                    assert (
                        abs(source["energy"] * avg / 4 - source["eta_inward_mean"])
                        < 2e-6
                    )


def test_bump_in_ray(monkeypatch):
    ordinary = p.ray.metric

    def metric(x, t, kind):
        if kind != "bump":
            return ordinary(x, t, kind)
        f, df, _, _ = ordinary(x, t, "exterior")
        f += 2 * t * p.bump(x)
        if 0.25 < x < 0.35:
            y = 10 * pi * (x - 0.25)
            df += 40 * pi * t * sin(y) ** 2 * sin(2 * y)
        return f, df, sqrt(f), df / (2 * f)

    monkeypatch.setattr(p.ray, "metric", metric)
    u = 0.20
    for x in (0.25, 0.30, 0.35):
        # Split angular quadrature at the start of the smooth perturbation.
        def observed(t):
            a, b = p.ray.flight(u, 0.25, 0.5, t, "bump")[:2]
            first = p.ray.record(a, b, 32)
            if x == 0.25:
                return first
            end, survey, _ = p.ray.flight(u, x, 0.5, t, "bump")
            rest = p.ray.record(end - a, lambda y: survey(a + y), 32)
            rest["moment"] += first["moment"]
            return rest

        d = 1e-5
        change = p.ray.changes(u, x, observed(d), observed(-d), d)
        assert (
            abs(p.prefix(u, x, change["z"], change["k"]) - (1 / u - 1 / x + p.bump(x)))
            < 2e-6
        )
        assert abs(change["k"] - 1 / (u * (1 - u * u))) < 2e-6


def test_sharp_endpoint_error_for_affine_D():
    # D(y)=3+4y, Q(y)=3y+2y². Opposite errors raise the fitted mean.
    left, right = 0.25, 0.4
    width = 1 / left - 1 / right
    mean, error = p.envelope(
        left, right, -0.03, 3 * width + 2 * width**2 + 0.04, 0.03, 0.04, 4
    )
    np.testing.assert_allclose(mean - 3, error, rtol=1e-14)
