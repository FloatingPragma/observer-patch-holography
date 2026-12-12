"""Check the signed c1 projection, free evolution and control rates."""

from model.candidate_laws.reciprocal_seam.openwave.row_04.equal_visit.acquire import (
    chart,
    HERE,
    WAITS,
    UNIT,
    digest,
    check_operations,
)
from model.candidate_laws.reciprocal_seam.openwave.row_04.equal_visit.check import bank
import numpy as np
import json
from fractions import Fraction as Q
from math import factorial


def test_echo():
    check_operations()
    # Bare signs in the order stay, move. Projection is after exchange,
    # with both private coin labels. Each sharp output gets both histories.
    for sign in (1, -1):
        beta = np.array([0, sign, -sign, sign, -sign]) / 2
        blank = np.eye(5)[0]
        adjoint = np.eye(5) - np.outer(blank - beta, blank - beta)
        arms = np.zeros((5, 2))
        arms[[1, 3], 1] = -sign / 2
        arms[[2, 4], 0] = sign / 2
        amplitudes = adjoint @ arms
        assert np.all(amplitudes[0] == -0.5)
        for selected in ([1, 3], [2, 4]):
            a = amplitudes[selected]
            np.testing.assert_array_equal(a.T @ a, np.array([[1, -1], [-1, 1]]) / 8)


def test_bound():
    edge = Q(615, 10000)
    assert Q(49, 12) * Q(6, 5) / 36**2 < edge**2
    assert 1 - edge + edge**2 / 2 - edge**3 / 6 > Q(94, 100)
    dest = json.loads((HERE / "result.json").read_bytes())
    assert digest(HERE / "trials.json") == dest["source_sha256"]
    for kind in ["all", "native"]:
        x = dest[kind]
        assert x["one_min"] > x["detector_lower"] > 0.958
        assert x["marked_max"] < 0.026
        assert [r["over_94"] for r in x["frozen"]] == [x["launching"]] * 2 + [0] * 4
    assert dest["native"]["contacts"] == 302 and dest["native"]["launching"] == 290
    assert dest["all"]["contacts"] == 8974 and dest["all"]["launching"] == 8605


def test_propagation():
    # Every eigenvalue of every chart. Advance both real quadratures
    # from a unit kick and compare the two independently rotated words.
    data = json.loads((HERE / "trials.json").read_bytes())
    for line in data["charts"]:
        t, c, A, D, strict, sha = chart(line["level"])
        k = np.linalg.eigvalsh((c.T @ c).toarray() / np.sqrt(np.outer(A, A)))[1:]
        omega = np.sqrt(k * (1 - k / 36))
        R = 1 - k / 18 - 1j * omega / 3
        q = np.zeros_like(k)
        y = np.zeros_like(k)
        z = []
        for n in range(max(WAITS) + 3):
            z.append((omega * q + 1j * (y - k * q / 6)) / np.sqrt(36 * omega))
            if n == 0:
                y -= 1
            y -= k * q / 3
            q += y / 3
        for n in WAITS:
            for j in (1, 2):
                np.testing.assert_allclose(z[n + j], R**n * z[j], atol=1e-12, rtol=0)
    assert 2 * 0.0352**13 / factorial(13) / (1 - 0.0352 / 14) < 1e-27


def test_small():
    data = json.loads((HERE / "trials.json").read_bytes())["charts"][0]
    r = np.array(data["rows"])
    lag = bank(data)
    assert lag.shape == (101, 6)
    live = r[:, 3] != 0
    np.testing.assert_allclose(lag[:, 0], r[live, 8] / UNIT, atol=1e-11, rtol=0)
    assert np.all(r[~live, 3:11] == 0)


def test_frequency():
    from .lines import experiment

    data = json.loads((HERE / "lines.json").read_bytes())
    fresh = experiment()
    k = np.array(data["k"])
    omega = np.sqrt(k * (1 - k / 36))
    for a, b in zip(data["contacts"], fresh["contacts"], strict=True):
        assert tuple(a["owners"]) == tuple(b["owners"])
        for label, factor in [
            ("observed", np.ones_like(k)),
            ("control", 1 + k / (9 + k)),
        ]:
            s = np.array(a["kick_squared"]) * factor / (36 * omega)
            first = s * k / 18 * np.exp(-sum(s)) / 4
            second = first * s * (2 - k / 18)
            for key, expect in [
                ("one", first),
                ("two", second),
                ("strength", factor / 54),
            ]:
                for x in [a, b]:
                    np.testing.assert_allclose(x[label][key], expect, atol=0, rtol=1e-9)


def test_detector_floor():
    s, b = Q(3514, 100000), Q(5666, 100000)
    assert s * s > Q(6, 5) / 36**2 * Q(4, 3)
    assert b * b > Q(104, 100) / 18**2
    assert (b + Q(15, 4) * s * s + 2 * s**3 / (1 - Q(5, 16) * s)) / (1 + b / 2) < Q(
        5969, 100000
    )
    assert 1 - b + b * b / 2 - b**3 / 6 > Q(94491, 100000)
