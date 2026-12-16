"""Check the measured slopes by an independent dispersion calculation."""

import json
from math import asin, cos, pi, sqrt

import numpy as np

from . import fringes as f


def analytic(n, mode):
    u, v = mode
    a = 2 * pi / n
    s = 3 - sum(cos(a * k) for k in (u, v, u - v))
    return np.array([-2 * asin(sqrt(s / 18)), a * (u - v / 2)])


def test_phases_and_detector_standards():
    for n in f.SIZES:
        panel = {
            mode: f.samples(n, mode) for pair in (*f.CLOCKS, *f.MARKS) for mode in pair
        }
        for mode, signal in panel.items():
            k = analytic(n, mode)
            assert abs(k[0]) < pi and abs(k[1]) < pi / 2
            np.testing.assert_allclose(f.slopes(signal), k, atol=1e-12, rtol=0)
            expected = np.exp(1j * np.array([k @ [t, x] for x, t in f.stops(n)]))
            np.testing.assert_allclose(signal, expected, atol=1e-9, rtol=0)
        result = f.read(panel, n)
        changed = {k: (1 + 2j * (i + 1)) * v for i, (k, v) in enumerate(panel.items())}
        new = f.read(changed, n)
        np.testing.assert_allclose(
            result["calibration"], new["calibration"], atol=1e-12, rtol=0
        )
        for old, modified in zip(result["patterns"], new["patterns"], strict=True):
            assert abs(old["contraction"] - modified["contraction"]) < 1e-12


def test_reciprocal_contraction_and_counterexample_at_coarse_spacing():
    ref = json.loads(f.OUT.read_text())
    data = json.loads(json.dumps(f.report()))
    panels = data.pop("panels")
    rows = ref.pop("panels")
    assert data == ref
    for actual, saved in zip(panels, rows, strict=True):
        p, q = actual.pop("patterns"), saved.pop("patterns")
        for a, b in [(actual, saved), *zip(p, q, strict=True)]:
            assert a.keys() == b.keys()
            for name in a:
                np.testing.assert_allclose(a[name], b[name], atol=2e-9, rtol=0)
        if actual["period"] == 128:
            assert p[1]["no_contraction_error"] < 0.004 < 0.1 < p[1]["held_error"]
        else:
            assert all(x["held_error"] < x["no_contraction_error"] for x in p)
    assert abs(actual["speed"] - 0.6) < 0.000013
    assert abs(actual["tick_ratio"] - 0.8) < 0.000005
    assert max(abs(x["contraction"] - actual["predicted"]) for x in p) < 0.00015
    assert max(x["held_error"] for x in p) < 0.00166
    assert min(x["no_contraction_error"] for x in p) > 0.1
    assert p[0]["common_time"] > 1.24
    assert abs(p[1]["common_time"] - 0.8) < 1e-11
