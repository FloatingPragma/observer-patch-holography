"""Small archived spheres, finite measurement identities and the Level 8 comparisons."""

import json
from math import comb

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import hyp1f1

from . import merged_chart as mc
from . import merged_sky as ms
from .merged_source import recurrence


def read(name):
    return json.loads((ms.HERE / (name + ".json")).read_bytes())


def test_charts():
    checks = read("check_merged")
    for row, check in zip(read("merged_chart"), checks, strict=True):
        assert all(
            row[k] == check[k] for k in ("level", "max_relay", "no_local_radiation")
        )
        level = row["level"]
        if level == 8:
            assert row == read("merged_counts")["chart"]
            assert max(check["staggered_error"]) < 1e-11
            continue
        chart = mc.board(level)
        assert chart.summary == row
        assert chart.area.sum() == pytest.approx(row["owners"] / 2)
        assert row["faces"] + row["component"] == row["seams"] + 2
        assert np.max(abs(chart.k @ np.sqrt(chart.area))) < 2e-15
        for face in range(20):
            labels, xy, receiver = mc.block(chart, level, face)
            assert len(labels) == (2**level + 1) * (2**level + 2) // 2
            assert chart.member[receiver]
            assert np.linalg.norm(xy.mean(axis=0)) < 1e-12


def test_pair_response():
    chart = mc.board(1)
    w, vectors = np.linalg.eigh(chart.matrix.toarray())
    assert abs(w[0]) < 1e-12 < w[1] and w[-1] <= 9
    theta = 2 * np.arcsin(np.sqrt(w[1:]) / 6)
    omega = 3 * np.sin(theta)
    # Read individual seams in the response formula. Their zero mode vanishes.
    ap = chart.k[[0, 2, 6, 8]]
    b = ap @ vectors[:, 1:]

    def imaginary(n):
        return -(b * (9 * np.sin(n * theta) / omega)) @ b.T

    def mean(n):
        return np.eye(4) + (b * ((np.cos(n * theta) - 1) / w[1:])) @ b.T

    for n, output in enumerate(recurrence(chart, ap, np.eye(4), 31)):
        np.testing.assert_allclose(
            output, 9 * (2 * mean(n) - mean(n + 1) - mean(n - 1)), atol=2e-13
        )
        np.testing.assert_allclose(
            output, (imaginary(n - 1) - imaginary(n + 1)) / 6, atol=2e-13
        )


def test_projection_trial():
    # Fourier projection on a finite honeycomb. The zero channel has rank one.
    z = np.exp(2j * np.pi * np.arange(9) / 9)
    diags = []
    for a in z:
        for b in z:
            d = np.array([[1, -1], [a, -1], [b, -1]])
            diags.append(np.diag(d @ np.linalg.pinv(d)).real)
    alpha = np.mean(diags, axis=0)
    np.testing.assert_allclose(alpha, (2 * len(z) ** 2 - 1) / (3 * len(z) ** 2))
    p, q, t, r = 225 / 256, 31 / 256, 768 / 287, 2 / 3
    cost = p - 2 * t * p * q * r + t * t * p * q * (p * r + (q - p) * r * r)
    assert cost == pytest.approx(50625 / 73472)


def test_training():
    for radius in (1, 4, 8, 12):
        m = 6 * radius**2
        n = np.arange(m + 1)
        for w in (0, 0.04, 1.5, 9):
            lag = np.cos(n * np.arccos(1 - w / 18))
            assert ms.blur(lag, radius) == pytest.approx((1 - w / 36) ** m, abs=2e-13)
        tail = sum(2 * comb(2 * m, m - i) for i in range(12 * radius + 1, m + 1)) / 4**m
        assert tail <= 2 * np.exp(-24)
    with pytest.raises(ValueError):
        ms.fit_self([0], 1)
    for t in (-2, 0, 1.33):

        def integrand(k, t=t):
            return 2 * k**3 * np.exp(-k * k) * np.cos(t * k)

        assert quad(integrand, 0, np.inf)[0] == pytest.approx(
            hyp1f1(2, 0.5, -t * t / 4)
        )


def test_predictions():
    n, e = ms.rays()
    np.testing.assert_allclose(
        np.einsum("jki,jkl->jil", e, e),
        np.eye(3) - n[:, :, None] * n[:, None, :],
        atol=1e-14,
    )
    g = ms.gains()
    for part in (g[:, :2], g[:, 2:]):
        np.testing.assert_allclose(part.T @ part, np.eye(part.shape[1]), atol=1e-14)
    assert not (g[:, 0] * g[:, 1]).any()
    records = read("merged_counts")
    assert len(set(records["stations"])) == 20
    predictions = ms.report(records)
    for row, estimate, saved in zip(
        records["runs"], predictions, read("merged_response"), strict=True
    ):
        training = {"training": row["training"], "radius": row["radius"]}
        for key, val in ms.forecast(training).items():
            np.testing.assert_allclose(val, saved[key], atol=1e-12)
        assert estimate["max_errors"] == pytest.approx(saved["max_errors"])
        assert min(estimate["fit"]) > 73472 / 50625
        assert max(estimate["max_errors"][a] for a in "AB") < 0.021
        assert estimate["max_errors"]["uncorrected"] > 0.19
        assert (
            np.linalg.norm(np.subtract(estimate["reversed_direction"], estimate["A"]))
            > 0.07
        )
    end = predictions[-1]
    assert max(end["max_errors"][a] for a in "AB") < 0.009
    assert min(end["weight_below_inverse_radius"]) > 0.36
    assert ms.low_band(np.transpose(records["runs"][0]["training"])[0], 4, 0.5) == 0.0
    assert abs(end["angular_limit"][0] - end["A"][0]) > 0.03


def test_one_patch():
    from .merged_overlap import target

    run = read("merged_overlap")
    assert run["chart"] == read("merged_counts")["chart"]
    for case in run["tests"]:
        d = np.array(case["offset"])
        cross = np.array(case["cross"])
        assert case["stations"][0] == 65535 != case["stations"][1]
        assert np.linalg.norm(d) == pytest.approx(np.sqrt(2))
        t = target(d)
        np.testing.assert_allclose(t, case["prediction"], atol=1e-12)
        np.testing.assert_allclose(t @ d, 0, atol=1e-14)
        assert np.linalg.norm(t, 2) == pytest.approx(np.exp(-0.5))
        assert abs(cross - t).max() == pytest.approx(case["max_error"], abs=1e-12)
        assert case["aligned_error"] < 1e-12
        assert np.linalg.norm(cross, 2) < 0.61
        assert case["max_error"] < 0.004
    assert run["tests"][-1]["max_error"] < 0.0007
