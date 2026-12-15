"""Use the earlier quarter-phase arms, exact guide formula and held gain control."""

from itertools import product
import json
import math
import numpy as np
import pytest
from . import phase_reversal as p


@pytest.fixture(scope="module")
def record():
    saved = json.loads(p.OUT.read_bytes())
    live = p.report()

    def compare(a, b, path=()):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for key in a:
                compare(a[key], b[key], (*path, key))
        elif path[:2] == ("null", "delayed") and path[-1] in {"shape", "halving"}:
            # A phase sum of order 7e-9 amplifies one ulp to about 8e-9.
            # Compare both ratios in the units of the original readings.
            for panel, ratio in ((live, a), (saved, b)):
                check_delayed_ratios(panel["null"]["delayed"], path[-1], ratio)
        elif a is None or isinstance(a, str):
            assert a == b
        else:
            np.testing.assert_allclose(a, b, atol=2e-9, rtol=0)

    compare(live, saved)
    return live


def check_delayed_ratios(panel, key, ratio):
    """The fixed phase difference is independent of both lag and movement."""
    y = np.asarray(panel["readings"])
    sums = (y[:, :, 0] - y[:, :, 1]).sum(axis=1)
    assert np.min(abs(sums)) > 1e-10
    # Each sum uses four readings. Compare the asymmetry to zero and
    # the halving factor to one, allowing eight ulps per original reading.
    ulp = np.spacing(np.max(abs(y)))
    if key == "shape":
        np.testing.assert_allclose(
            np.asarray(ratio) * sums, 0, rtol=0, atol=4 * 8 * ulp
        )
    else:
        assert abs((ratio - 1) * sums[0]) <= 8 * 8 * ulp


def test_delayed_ratio_resolution(record):
    y = record["null"]["delayed"]["readings"].copy()
    y[0, 0, 0] = np.nextafter(y[0, 0, 0], np.inf)
    panel = p.contrast(y)
    for key in ("shape", "halving"):
        check_delayed_ratios(panel, key, panel[key])
        with pytest.raises(AssertionError):
            check_delayed_ratios(panel, key, panel[key] + 1e-4)


def test_common_clock_and_independent_pilots(record):
    old = json.loads(p.c.OUT.read_bytes())["trials"]
    a = old["shuffled"]["recurring"]
    delta = (old["up"]["recurring"] - old["down"]["recurring"]) / 4
    g = old["shuffled"]["clicks"][3]
    eta = (old["up"]["clicks"][3] - old["down"]["clicks"][3]) / 4
    theory = p.guide.theory(193)
    for rule, label in enumerate(("fixed", "scaled")):
        data = record[label]
        for s, phase in product(p.DS.flat, (1, -1)):
            rho = p.launches(rule, s, phase)
            assert np.min(np.linalg.eigvalsh(rho)) > 0.02
            k = p.c.rr.Q.T @ rho.sum(0) @ p.c.rr.Q
            assert np.allclose(k, np.eye(2) * (p.c.ORIGIN + s) / 2)
        step = p.DS / p.c.ORIGIN
        np.testing.assert_array_equal(data["signed_lags"], p.N * p.DS)
        delta_price = a * (1 + step[..., None]) + delta * (
            1 + rule * step[..., None]
        ) * [1, -1]
        shift = g * (1 + step[..., None]) + eta * (1 + rule * step[..., None]) * [1, -1]
        np.testing.assert_allclose(data["local"]["readings"], shift, atol=2e-12, rtol=0)
        np.testing.assert_allclose(
            data["delayed"]["readings"], delta_price, atol=1e-8, rtol=0
        )
        k = (
            np.pi
            * p.N**2
            * np.array([p.guide.smooth(theory, i).real for i in (192, 96)])
        )
        guided = shift * (g + eta * np.array([1, -1])) * k[:, None, None]
        np.testing.assert_allclose(
            data["guided"]["readings"], guided, atol=2e-9, rtol=0
        )
        for op in ("guided", "conditional_action"):
            assert data[op]["shape"][0] == pytest.approx((1 + rule) / 16)
            assert abs(data[op]["halving"] - 4) < 0.0007
            other = p.contrast(-0.32 * data[op]["readings"] + 7)
            assert data[op]["relative_gain"] == pytest.approx(other["relative_gain"])
        assert data["conditional_action"]["relative_gain"] == pytest.approx(
            a * delta / (a * a + delta * delta)
        )
        assert 0.0544 < data["guided"]["relative_gain"] < 0.0546
        for op in ("local", "delayed"):
            assert data[op]["halving"] == pytest.approx(1)
            assert data[op]["relative_gain"] is None


def test_blind_phase(record):
    null = record["null"]
    assert max(abs(null["conditional_action"]["phase_sum"])) < 1e-10
    assert abs(null["guided"]["phase_sum"][0]) > 0.12
    assert max(abs(null["delayed"]["phase_sum"])) < 1e-8


def test_resolution(record):
    tick = 1e-8
    assert record["mass_weight_sum"] * tick * p.N < 0.5
    e = 1e-5
    # Each sign pilot has errors bounded by four and four root two
    # times the sign probability error. Both true pilots have norm <= 1.
    b = 1e-12
    error = (4 + 4 * math.sqrt(2)) * b + 16 * math.sqrt(2) * b * b
    assert np.max(abs(record["guide_response"])) < 577
    assert np.pi * p.N**2 * 0.16**2 * error + 577 * (0.32 * tick + tick**2) < e
    for label in ("fixed", "scaled", "null"):
        assert np.max(record[label]["local"]["readings"]) + tick < 0.16
        assert np.max(record[label]["reference"][:, 1]) + tick < 0.16
    for label in ("fixed", "scaled"):
        for op in ("guided", "conditional_action"):
            t = record[label][op]
            tv = abs(t["phase_sum"][0])
            assert (1 + 0.125) * 4 * e / (tv - 4 * e) < 0.0008
            assert (1 + 4.001) * 4 * e / (tv - 4 * e) < 0.0035
            assert (3 * 4 * e / 8 + 0.055 * 2 * e) / (
                abs(t["half_mean_shift"]) - 2 * e
            ) < 0.000003


def test_independent_phase_gains(record):
    e = 1e-5
    for label, targets in (
        ("fixed", (0.89631883655, 0.99805365532)),
        ("scaled", (1, 1)),
        ("null", (1.01246580323, 1)),
    ):
        for op, expected in zip(("guided", "conditional_action"), targets, strict=True):
            table = record[label][op]["readings"]
            assert min(abs(table[0, 0] - table[0, 1])) > 0.55
            assert min(abs(table[1].sum(0) - table[0].sum(0))) > 13
            assert record[label][op]["branch_ratio"] == pytest.approx(
                expected, abs=1e-10
            )
            shifted = table * [2.1, -0.7] + [4.2, 6.7]
            assert p.contrast(shifted)["branch_ratio"] == pytest.approx(
                expected, abs=1e-10
            )
    a, b = 2 * e / 0.55, 4 * e / 13
    assert 1.013 * ((1 + a) * (1 + b) / ((1 - a) * (1 - b)) - 1) < 0.000081
