"""Cross-gradient predictions from prior one-gradient readings inside v5 World."""

import json
from math import asin, cos, hypot

import numpy as np
import pytest

from ..world.frames import frames
from . import cross_pitch as cp
from . import wave


@pytest.fixture(scope="module")
def report():
    return cp.report()


def test_receivers_and_record(report):
    homes, views = frames()
    assert len(views) == 28
    assert report["receivers"] == [1597150790, 1597150796]
    for _, j, chart in views:
        for h in report["receivers"]:
            assert [
                x
                for x in chart
                if chart[x] == chart[h]
                and homes[x]["versions"][j] == homes[h]["versions"][j]
            ] == [h]
    frozen = json.loads(cp.OUT.read_text())
    assert frozen.keys() == report.keys()
    for key in report.keys() - {"comparisons"}:
        assert report[key] == frozen[key]
    for a, b in zip(report["comparisons"], frozen["comparisons"], strict=True):
        assert a.keys() == b.keys()
        for key in a:
            np.testing.assert_allclose(a[key], b[key], rtol=0, atol=1e-12)


def test_held_rates_and_end_control(report):
    assert len(report["comparisons"]) == 16
    for row in report["comparisons"]:
        assert max(row["max_rate_error"][:2]) < 1e-12
        assert min(row["max_drift_error"][:2]) > 0.004
        assert max(abs(x) for x in row["centre_phase"][:2]) < 1e-12
        # The third return has reached the end of the uniform interior.
        assert row["max_rate_error"][2] > 0.039
        assert abs(row["centre_phase"][2]) > 0.007


def test_independent_quadratures_and_error_budget():
    eps = wave.EPS
    assert eps == 1e-9
    # At most 1 for the direct ratio, 2 for the quadrature ratios.
    radius = 2 * hypot(7, 3) * eps / (0.144 - eps)
    assert asin(radius / 1.54) + 1e-12 < 1e-7
    for arm, scan, rates, _, _ in cp.runs():
        assert rates[:, :, 0].min() > 0.144
        assert abs(cp.decode(rates)[:, :2].sum(axis=0)).min() > 1.54
        # Check each complex product against the two-contact expansion.
        d = (2 * arm["field"] + 3) / 72
        w = hypot(d, np.pi / 4)
        a = cos(w) + 1j * d * np.sin(w) / w
        p = (np.pi / 4 * np.sin(w) / w) ** 2

        def diagonal(k, d=d, a=a, p=p):
            u = np.exp(1j * d) * a**2 + p * np.exp(1j * k)
            return np.array([u, 2 * u.real * u - 1])

        expected = diagonal(scan["launch"]) * diagonal(0).conj()
        np.testing.assert_allclose(
            cp.decode(rates)[:, :2], [expected, expected.conj()], atol=1e-12, rtol=0
        )
        # Allow the measured centre-phase error in *either* eigenphase.
        freq, k, d0 = scan["omega"], abs(scan["k"]), arm["gap"]
        assert freq < 0.31 and d0 < 0.11
        lo = (freq - 1.4e-7) ** 2 / ((d0 + 8e-8) ** 2 + (0.5 + 2e-9) * (k + 4e-8) ** 2)
        hi = (freq + 1.4e-7) ** 2 / ((d0 - 8e-8) ** 2 + (0.5 - 2e-9) * (k - 4e-8) ** 2)
        if k < 0.2:
            assert 1 - 0.00026 < lo <= hi < 1 + 0.00026
        else:
            assert hi < 1 - 0.0048
