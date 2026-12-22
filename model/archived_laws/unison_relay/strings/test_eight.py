"""Regression on delivered panels and separate algebra controls for the tests."""

import json
from math import erfc, exp, pi, sqrt
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest
from scipy.optimize import minimize_scalar

from ..echo.test_echo import compare
from . import eight


@pytest.fixture(scope="module")
def panels():
    # Keep exactly the two whitened input matrices for independent checks.
    with patch.object(eight, "rank_test", wraps=eight.rank_test) as call:
        results = eight.report()
    assert call.call_count == 2
    return results, dict(
        zip(("single", "multiple"), [c.args for c in call.call_args_list], strict=True)
    )


def check_rank_tails(result):
    for name in ("single", "multiple"):
        panel = result[name]
        for row in panel["tests"]:
            k = row["rank_at_most"] + 1
            if panel["control_singular"][k - 1] < 1e-8:
                assert row == {"rank_at_most": k - 1, "identified": False}
                continue
            block = np.asarray(row["block"])
            assert block.shape == (k, k)
            least = sqrt(np.linalg.eigvalsh(block.T @ block)[0])
            assert least == pytest.approx(row["least"])
            if k == 2:
                tail = exp(-(least**2) / 2)
            else:
                tail = erfc(least / sqrt(2)) + sqrt(2 / pi) * least * exp(
                    -(least**2) / 2
                )
            assert row["tail"] == pytest.approx(tail, rel=1e-9, abs=0.0)


def test_delivered_scores(panels):
    results, inputs = panels
    saved = json.loads(Path(__file__).with_name("eight.json").read_bytes())
    compare(results, saved)
    check_rank_tails(results)
    assert results["bearing"]["seals"] == 6080
    for name, n in (("single", 256), ("multiple", 56)):
        panel = results[name]
        assert panel["n"] == n
        control, data = inputs[name]
        assert control.shape == data.shape == (25, 8 * n)
        assert panel["tests"][0]["tail"] < 1e-20
        assert all(abs(p[0] - 1) < 1e-10 for p in panel["profiles"])
    assert results["single"]["control_singular"][2] < 1e-10
    assert results["multiple"]["control_singular"][2] > 0.8
    assert results["multiple"]["tests"][1]["tail"] > 0.9


def recurrence(control, observed, h):
    """Minimize independently in cosine, using explicit time-shift matrices."""
    m = np.eye(len(control))
    avg = (m[: -2 * h] + m[2 * h :]) / 2
    center = m[h:-h]
    a, b = avg @ control, center @ control
    residual = a - b * (np.sum(a * b) / np.sum(b * b))
    p, q = avg.T @ residual, center.T @ residual
    # Complete the square before minimizing the standardized contrast.
    w = np.sum(q * q)
    shift = np.sum(p * q) / w
    r = p - shift * q
    base = np.sum(r * r)
    x, y = np.sum(r * observed), np.sum(q * observed)

    def z(c):
        return (x + (shift - c) * y) / sqrt(base + (shift - c) ** 2 * w)

    fit = minimize_scalar(z, method="bounded", bounds=(-1, 1))
    return min((z(t), t) for t in (-1, fit.x, 1))


@pytest.mark.parametrize("name", ["single", "multiple"])
def test_recurrence_bound(panels, name):
    results, inputs = panels
    control, data = inputs[name]
    result = results[name]["oscillator"]
    expected, h = max((recurrence(control, control, d)[0], d) for d in range(1, 13))
    assert h == result["lag"] == 8
    assert expected == pytest.approx(result["expected"])
    z, c = recurrence(control, data, h)
    assert z == pytest.approx(result["least_z"])
    assert c == pytest.approx(result["cosine"])
    assert erfc(z / sqrt(2)) / 2 == pytest.approx(result["tail"])
    assert (result["tail"] < 0.01) == (name == "multiple")


def test_oscillator_null_and_interior(panels):
    # Algebra-only controls. No simulated history or empirical score here.
    _, inputs = panels
    control, _ = inputs["multiple"]
    t = np.arange(25)[:, None]
    common = np.cos(0.91 * t) * control[:1] + np.sin(0.91 * t) * control[1:2]
    assert eight.oscillator(control, common)["least_z"] <= 1e-10
    assert eight.oscillator(control, control)["tail"] < 0.01
    negative = eight.oscillator(control, -control)
    z, c = recurrence(control, -control, negative["lag"])
    assert abs(c) < 0.99
    assert z == pytest.approx(negative["least_z"])
    assert c == pytest.approx(negative["cosine"], abs=1e-5)


def test_rank_null_sensitivity():
    # Deterministic singular values for rank one, two and three.
    control = np.diag([12.0, 10.0, 8.0, 0.0])
    for rank in (1, 2, 3):
        x = control.copy()
        x[rank:] = 0
        for row in eight.rank_test(control, x)["tests"]:
            assert (row["tail"] < 0.01) == (rank > row["rank_at_most"])
