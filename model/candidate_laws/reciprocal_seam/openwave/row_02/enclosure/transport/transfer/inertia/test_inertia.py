"""Independently locate the lines, assess errors and check detection controls."""

from fractions import Fraction as F
from itertools import product
import json
import numpy as np
import pytest

from . import angle, measure as m


def data():
    return json.loads(m.OUTPUT.read_bytes())


def test_records():
    d = data()
    m.check_readings(m.run(), d)
    assert d["single_rest_energy"] is None
    assert d["opening"]["lead"] == 79044661257994
    assert len(set(d["opening"]["sites"])) == 12
    assert [x["seat"] for x in d["opening"]["events"]].count(5) == 2
    for panel in d["panels"]:
        rows = panel["lines"]
        assert rows[1]["stay"] == 0
        assert min(r["move"] for r in rows) > 1e-5
        assert sum(r["move"] for r in rows) < 0.17
        for r in rows:
            assert (
                abs(r["energy"] - r["contact"] - r["potential"] - r["radiation"])
                < 3e-10
            )
        assert m.read(panel["fixed_oscillator"]) is None


def test_detector_and_larger_basis():
    for panel in data()["panels"]:
        j = panel["gain"]
        fresh = angle.acquire(j, size=16)
        measured = angle.decode(fresh, j)
        target = [r["slope"] for r in panel["lines"]]
        np.testing.assert_allclose(measured, target, rtol=0, atol=1e-8)
        fresh[0]["plus"][2] += 0.000001
        assert abs(angle.decode(fresh, j)[2] - target[2]) > 0.00036
        # Ideal mechanical reader with a known intercept and a 2nd gap.
        ideal = [dict(energy=d, slope=2 / (7 + d)) for d in (0, 1, 3)]
        assert m.read(ideal)["miss"] == 0
        assert m.read(ideal)["inferred_from_first"] == 7


def test_resolution_and_component_signs():
    assert all(
        sum(w * q**p for w, q in zip((15, -6, 1), (1, 2, 3))) == 0 for p in (2, 4)
    )
    x = np.array(angle.PHASES) / 0.15
    bound = (
        0.2
        / 0.15**2
        * np.dot(
            abs(np.array(angle.WEIGHTS)),
            x**6 * (8 / (1 - x * x) + 2 * x * x / (1 - x * x) ** 2),
        )
    )
    assert bound < 4.6e-8
    for panel in data()["panels"]:
        r = panel["lines"]
        widths = (1.1e-8, 1.0e-9, 1.4e-8)
        for name, err in zip(
            ("contact", "potential", "radiation"), widths, strict=True
        ):
            assert r[2][name] - 2 * r[1][name] + r[0][name] + 4 * err < 0
        # Check all adversarial signs, independent of the linear fit.
        miss = []
        for signs in product((-1, 1), repeat=6):
            c, b, a = [t["slope"] + 1e-5 * i for t, i in zip(r, signs[:3], strict=True)]
            e, f, g = [
                t["energy"] + 1e-5 * i for t, i in zip(r, signs[3:], strict=True)
            ]
            assert 1 / a - 2 / b + 1 / c > 0
            fit = 1 / c + (1 / b - 1 / c) * (g - e) / (f - e)
            miss.append(1 / fit - a)
        # Independent gap errors permit more changes than a shared baseline.
        assert min(miss) >= panel["minimum_miss"] - 5.1e-10
        c, b, a = (t["slope"] + i * 1e-5 for i, t in zip((1, -1, 1), r, strict=True))
        e, f, g = (t["energy"] for t in r)
        inverse = 1 / c + (1 / b - 1 / c) * (g - e + 2e-5) / (f - e - 2e-5)
        assert abs(1 / inverse - a - panel["minimum_miss"]) < 5.1e-10
        assert min(miss) > 0.0002


def test_bad_eigenvector_fails_and_third_cost_resolved():
    v = np.zeros(32)
    v[0] = 1
    with pytest.raises(AssertionError):
        m.certify(0, 1.0, 0.0298544724, 0.9762864719, v, np.zeros_like(v), 0.9905741537)
    # Independent exact potential solve from signed sums and zero circulation.
    for j, h in enumerate(data()["hops"]):
        rim = list(map(F, h["rim"]))
        assert sum(rim) == 0
        for i in range(6):
            assert rim[i] - rim[i - 1] == int(i % 2 == 0) - 3 * int(i == j)
        assert (sum(x * x for x in rim) + 3) / 36 == F(h["stationary"])


def test_receiver_moments_and_single_setting():
    d = data()
    scopes = d["opening"]["surroundings"]
    assert scopes["enrolled"]["readings"] == ["3", "7/3", "41/27", "7/6"]
    assert F(scopes["three"]["readings"][-1]) - F(
        scopes["enrolled"]["readings"][-1]
    ) == F(11, 486)
    for key, row in scopes.items():
        x, y, z, w = [F(t) / 3 for t in row["readings"]]
        u = 9 * (x - y)
        v = 81 * (z - 3 * y + 2 * x)
        r = 729 * (x - w - 6 * u / 9 + 5 * v / 81)
        assert list(map(str, (u, v, r))) == row["moments"]
        assert u * r - v * v == (11 if key == "enrolled" else 0)
    for panel in d["panels"]:
        p = panel["probabilities"][-1]
        c = panel["gain"] * (np.array(p["plus"]) - p["minus"]) / p["q"]
        err = panel["gain"] * 6e-7 / p["q"]
        assert 1 / (c[2] + err) - 2 / (c[1] - err) + 1 / (c[0] + err) > 0.00011
