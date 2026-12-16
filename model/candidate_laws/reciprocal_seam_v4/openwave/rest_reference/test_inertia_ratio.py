"""Rebuild both dimensionless tests from raw stops and an unequal-mass control."""

from cmath import phase
from hashlib import sha256
import json
from math import cos, sin, sqrt

import pytest

from . import inertia_ratio as ir
from ..row_02.charged_pair.test_spectrum import INERTIA


def test_charged_records():
    saved = json.loads(ir.OUT.read_text())
    assert saved["holders"] == [4926, 4927, 4925, 4922, 214]
    assert ir.INERTIA == INERTIA
    for name, digest in saved["sha256"].items():
        assert sha256((ir.BASE / name).read_bytes()).hexdigest() == digest
    raw = json.loads((ir.BASE / "weigh.json").read_bytes())
    assert raw["archive_sha256"] == saved["archive_sha256"]
    assert raw["manifest_sha256"] == saved["manifest_sha256"]
    assert len(raw["layers"]) == 5
    for trial, arm in zip(raw["backgrounds"], saved["arms"], strict=True):
        f = trial["field"]
        assert f == arm["field"]
        p = {r["milliradians"]: r for r in trial["panels"]}
        lo, hi = arm["inertia_ratio"]
        neg, pos = INERTIA[f]
        assert lo == pytest.approx(float(pos[0]) / -float(neg[0]), abs=1e-14)
        assert hi == pytest.approx(float(pos[1]) / -float(neg[1]), abs=1e-14)
        assert 1 < lo < hi
        assert (0.52870 if f else 0.54812) < arm["positive_over_distant"][0]
        assert arm["positive_over_distant"][1] < (0.52872 if f else 0.54813)
        assert [row["milliradians"] for row in arm["records"]] == [4, 8, -4, -8]
        for row in arm["records"]:
            k = row["milliradians"]
            ratio, gap = ir.read(p[k])
            assert ir.meter.bounds(ratio) == pytest.approx(
                row["current_ratio"], abs=1e-13
            )
            assert ir.meter.bounds(gap) == pytest.approx(row["clock_split"], abs=1e-13)
            assert row["ratio_excess"][0] > (7e-6 if f else 5e-5)
            assert ratio.a - hi > (7e-6 if f else 5e-5)
            diff = []
            angles = []
            for branch, port in zip(
                p[k]["branches"], row["spatial_ports"], strict=True
            ):
                diff.append(branch["right"][1] - branch["right"][0])
                z = [complex(a - b, c - d) for ((a, b), (c, d)) in branch["clock"]]
                angles.append(-phase(z[1] / z[0]))
                assert port == pytest.approx(
                    [(1 + cos(k / 1000)) / 5, (1 + sin(k / 1000)) / 5], abs=1e-12
                )
            assert ratio.a < -diff[0] / diff[1] < ratio.b
            assert gap.a < angles[1] - angles[0] < gap.b
        for a, b in ((0, 1), (2, 3)):
            for key in ("current_ratio", "clock_split"):
                assert arm["records"][a][key][1] < arm["records"][b][key][0]


def test_real_controls():
    # Arbitrary nonlinear common momentum, unequal masses, arbitrary zeros.
    def read(k, convex=False):
        h = (k + 4 * k**3) ** 2
        m, n = 1.0, 1.3
        if convex:
            return n / m * (1 + 2 * h / m**2) / (1 + 2 * h / n**2)
        a, b = sqrt(m * m + h), sqrt(n * n + h)
        return b / a, 0.27 + b - (-0.46 - a)

    r, g = read(0.04)
    s, h = read(0.08)
    assert 1 < s < r < 1.3 and h > g
    assert read(0.08, True) > read(0.04, True) > 1.3


def test_native_spatial_comparison():
    # One full fresh paired replay including electric waits. The generator
    # repeats it for all eight settings and both compact line choices.
    data = json.loads((ir.BASE / "weigh.json").read_bytes())
    trial = data["backgrounds"][0]
    f = trial["field"]
    panel = next(p for p in trial["panels"] if p["milliradians"] == 8)
    actual = ir.replay(ir.guide.Guide(data["layers"], f), f, panel)
    for port in actual:
        assert port == pytest.approx(
            [(1 + cos(0.008)) / 5, (1 + sin(0.008)) / 5], abs=1e-12
        )
