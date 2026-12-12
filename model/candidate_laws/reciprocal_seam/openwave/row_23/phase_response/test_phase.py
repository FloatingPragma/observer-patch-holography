"""Independent interference by number sums and direct radial quadrature."""

import json
from fractions import Fraction
from itertools import combinations
import numpy as np
import pytest

from . import study as m

record = json.loads(m.FILE.read_bytes())


def test_replay():
    m.check(m.run(), record, m.TOL)


@pytest.fixture(scope="module")
def lines():
    t, C, A, D, _, sha = m.prior.src.chart(1)
    assert sha == record["archive_sha256"]
    i = t.seams.index((9, 37))
    # Direct seam eigensystem.
    c = C.toarray()
    k, G = np.linalg.eigh((c / A) @ c.T)
    mask = k > 1e-9
    angles = np.arccos(1 - k[mask] / 18)
    W = 6 * np.sin(angles)
    p = G[i, mask] ** 2 / 2 / W
    np.testing.assert_allclose(p, np.array(record["powers"]) / m.U, atol=1e-12, rtol=0)
    assert len(W) == 26
    assert np.max(abs(W - np.array(record["prices"]) / m.U)) < 1e-12
    return angles, W, p


def occupation(p, k):
    # Number distribution of D(sqrt(p))|k> by the creation-operator recursion.
    x = np.sqrt(p)
    n = np.arange(18)
    v = np.cumprod(np.r_[np.exp(-p / 2), x / np.sqrt(n[1:])])
    for step in range(1, k + 1):
        v = (np.sqrt(n) * np.roll(v, 1) - x * v) / np.sqrt(step)
    assert abs(v @ v - 1) < 2e-14
    return v * v


def test_all_signs(lines):
    a, W, p = lines
    ref = json.loads(m.prior.FILE.read_bytes())
    gap = float(Fraction(ref["gap"]))
    assert abs(gap + W @ p - float(Fraction(ref["prompt"]))) < 1e-13
    dist = np.array([[occupation(v, k) for v in p] for k in range(3)])
    for r in record["rows"]:
        n = r["age"]
        relative = np.exp(-1j * a[:, None] * n * (np.arange(18)[None, :]))
        z = (dist * relative[None]).sum(2) * np.exp(1j * np.outer(range(3), a * n))
        blank = z[0].prod() * np.exp(-1j * gap * n / 6)
        single = blank * z[1] / z[0]
        held = [single[i - 1] * z[1, j - 1] / z[0, j - 1] for i, j in record["held"]]
        grouped = np.array(r["one"] + r["native"]) @ np.array([1, 1j]) / m.U
        assert max(abs(np.r_[blank, single, held] - grouped)) < 2e-12
        assert (
            abs(max(abs(z[2] * z[0] / z[1] ** 2 - 1)) - r["same_error"] / m.U) < 1e-12
        )


def test_trigger(lines):
    _, W, _ = lines
    floor = float(Fraction(record["floor"]))
    diff = sorted((W[j] - W[i], i + 1, j + 1) for i, j in combinations(range(26), 2))
    high = sum(d > floor for d, _, _ in diff)
    assert high == record["switched"] == 262
    assert [list(x[1:]) for x in diff[-high - 1 : 1 - high]] == record["held"]
    assert record["held"] == [[16, 21], [13, 17]]
    # On both number probes, work probabilities are identical under an i phase.
    for r in record["rows"]:
        x, y = r["native"]
        assert r["switch"] == [x, [-y[1], y[0]]]


def test_dark_gaussian():
    # Direct quadrature over one arm's coherent powers. For fixed other
    # modes, at most one selected word can contribute to the varied phase.
    u, w = np.polynomial.laguerre.laggauss(20)
    x = u / 13
    idle, active = (w @ (np.exp(-x) * x**k) for k in [0, 1])
    change0 = w @ (2 * np.exp(-x) * (1 - np.exp(-x)))
    change1 = w @ (2 * x * np.exp(-x) * (1 - x * np.exp(-x)))
    prob = (
        262
        * (24 * change0 * active**2 * idle**23 + 2 * change1 * active * idle**24)
        / 26
    )
    fails = np.array(list(record["fails"].values())) / m.U
    np.testing.assert_allclose(
        fails,
        [[0, 0], [262 * active**2 * idle**24 / 2, prob / 2], [0, prob], [0.5, 0]],
        atol=1e-12,
        rtol=0,
    )
    assert 0.05 < prob < 0.051
    for k, v in record["counts"].items():
        assert (
            max(
                abs(
                    np.array(v) / record["attempts"]
                    - np.array(record["fails"][k]) / m.U
                )
            )
            < 0.0015
        )


def test_worst_case():
    p2 = 13**26 / 14**28
    limit = record["limit"] / m.U
    assert (1 - p2 * limit) ** record["attempts"] <= 0.01
    assert limit < 0.001478
    assert record["counts"]["registered"] == [0, 0]
    assert record["missed_shear"] / m.U > 0.00009


def test_flight(lines):
    a, W, p = lines
    ref = json.loads(m.prior.FILE.read_bytes())
    gap = float(Fraction(ref["gap"]))
    cost = float(Fraction(ref["floor"]))
    for r in record["rows"]:
        n = r["age"]
        k = np.array(r["native"]) @ np.array([1, 1j]) / m.U
        mask = np.triu(W[None, :] - W[:, None] > cost, 1)
        for j, sites in enumerate(record["held"]):
            i, h = np.array(sites) - 1
            raw = np.array(
                [occupation(x, int(z in [i, h]))[:2] for z, x in enumerate(p)]
            )
            prob = raw[:, 1] / raw[:, 0]
            block = np.exp(1j * ((a[i] + a[h] - gap / 6) * n)) * raw[:, 0].prod()
            t = prob * np.exp(-1j * n * a)
            block *= t @ mask @ t
            for name, theta in [("flight", n), ("reader", 1), ("bare", 0)]:
                obs = complex(*r[name][j]) / m.U
                assert abs(obs - k[j] - (1j**theta - 1) * block) < 3e-12


def test_joint_floor():
    delta = (1 - record["average"] / m.U) / 26
    assert np.exp(-record["attempts"] * delta) <= 0.01
    assert record["average"] / m.U > 0.999971
    # In the charge frame, missing any single occupation is bounded by
    # the sum of the 26 single-line click probabilities.
    for sign in [0, 1]:
        for active in range(27):
            assert int(sign + active > 0) <= sign + 26 * (active / 26)
