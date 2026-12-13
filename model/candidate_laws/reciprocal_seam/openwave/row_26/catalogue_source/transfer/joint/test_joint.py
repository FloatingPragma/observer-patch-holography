"""Recheck the receiver in physical bins, without Fourier summation."""

from fractions import Fraction
import json

import numpy as np
import pytest
from scipy.special import ndtr

from . import read as r


@pytest.fixture(scope="module")
def fixture():
    return r.source.fixture()


@pytest.fixture(scope="module")
def receipt():
    return json.loads((r.HERE / "readings.json").read_bytes())


def test_replay(receipt):
    assert r.run() == receipt


def test_all_messages(fixture):
    _, s, links, _, D, C = fixture
    ring = C[:, 0] + C[:, 1]
    assert D[:, [i for i, x in enumerate(ring) if x]].rank() == 9
    for stock in [s, *[row for _, row in r.tickets(s, links)]]:
        r.send(stock, links, C)
    # All powers have the same tag permutation (identity) and add.
    for m in range(197):
        assert 18 * (11 * m) % 197 == m
        for b in range(2):
            assert (15 * (-105 * (m - 35 * b)) + 35 * b) % 197 == m
    # Waiting nowhere erases the bit, even with the same ordered moves.
    _, _, kick = r.apply(s, links, r.HOLD + r.HOLD[::-1])
    assert not any(kick)


def test_bad_sender(fixture):
    _, s, links, _, _, C = fixture
    bad = s.copy()
    bad[664], bad[996] = s[996], s[664]
    _, _, kick = r.apply(bad, links, r.HOLD)
    jump = -C.T * C * C.T * kick / 9
    assert 9 * (jump[0] - jump[1]) != 119


def direct(fixture, k):
    """Condition on X, integrate each X bin then sum the even bit bins."""
    C = np.array(fixture[-1], float)
    G = C.T @ C
    modes, U = np.linalg.eigh(G)
    V = 9 * (U @ (np.diag(modes * np.sqrt(modes / (1 - modes / 36)))) @ U.T)
    L = np.array([[1.0, 0.0, 0.0], [1.0, -1.0, 0.0]])
    V = L @ V @ L.T
    sigma = np.sqrt(V[0, 0])
    beta = V[0, 1] / V[0, 0]
    width = np.sqrt(V[1, 1] - V[0, 1] * beta)
    arms = []
    if k:
        vectors, ages, p = r.source.seed(k)
        for v in vectors:
            E = C @ np.array(v, float).ravel()
            B = np.zeros(3)
            for age in range(ages[-1] + 2):
                if age - 1 in ages:
                    w = (
                        (1 - 2 * p if age - 1 == ages[1] else p)
                        * r.source.LIVE[k]
                        / (8 * len(vectors))
                    )
                    for sign in [-1, 1]:
                        arms.append((float(w), sign * (L @ C.T @ E)))
                B -= C.T @ E / 3
                E += C @ B / 3
    arms.append((1 - sum(q for q, _ in arms), [0.0, 0.0]))
    nodes, weights = np.polynomial.legendre.leggauss(5)
    a = np.arange(-540, 541)
    x = (a[:, None] + nodes / 2) / 3
    ans = np.zeros((197, 2))
    for mass, (mx, md) in arms:
        pdf = (
            mass
            * weights[None, :]
            / (6 * sigma * np.sqrt(2 * np.pi))
            * np.exp(-0.5 * ((x - mx) / sigma) ** 2)
        )
        mu = md + beta * (x - mx)
        bit0 = np.zeros_like(mu)
        for j in range(-14, 15):
            z = 119 / 9
            bit0 += ndtr(((2 * j + 0.5) * z - mu) / width) - ndtr(
                ((2 * j - 0.5) * z - mu) / width
            )
        np.add.at(ans[:, 0], a % 197, (pdf * bit0).sum(axis=1))
        np.add.at(ans[:, 1], a % 197, (pdf * (1 - bit0)).sum(axis=1))
    return ans


def test_blind_mixtures(fixture, receipt):
    blank, a, b = [direct(fixture, k) for k in (0, 4, 7)]
    for k, row in zip((0, 4, 7), (blank, a, b), strict=True):
        np.testing.assert_allclose(
            row.ravel(), receipt["readings"][str(k)], rtol=0, atol=8e-16
        )
    # Two unseen mixed banks. Use only two measured harmonics, predict the
    # complete histogram including the complementary bit, and price the work.
    left = (5 * a + 2 * b + 4 * blank) / 11
    right = (a + 9 * b + 3 * blank) / 13
    y, z = np.indices(a.shape)
    for key in ["first", "both"]:
        table = receipt[key]
        measurements = np.array(
            [
                np.sum(
                    (left - right) * np.cos(2 * np.pi * i * y / 197) * (-1.0) ** (j * z)
                )
                for i, j in table["characters"]
            ]
        )
        p, q = np.linalg.solve(np.array(table["columns"]).T, measurements)
        np.testing.assert_allclose(
            p * (a - blank) + q * (b - blank), left - right, rtol=0, atol=1e-14
        )
        price = measurements @ table["energy_reader"]
        expected = (5 / 11 - 1 / 13) * r.source.clock(4) / 45 + (
            2 / 11 - 9 / 13
        ) * r.source.clock(7) * 29 / 1440
        assert abs(price - expected) < 1e-12
        assert abs(p - q) > 0.1
    # Dropping the second character loses identifiability.
    firstA, firstB = np.array(receipt["both"]["columns"])[:, 0]
    assert 0 < firstA / firstB < 1
    assert (
        abs(r.source.clock(4) / 45 - firstA / firstB * r.source.clock(7) * 29 / 1440)
        > 0.005
    )


def test_register_capacity(receipt):
    b = np.array(receipt["readings"]["7"]).reshape((197, 2))
    for noise in (b, b.sum(axis=1, keepdims=True)):
        result = np.zeros_like(noise)
        for j in range(len(noise)):
            for k in range(noise.shape[1]):
                result += np.roll(noise, (j, k), axis=(0, 1)) / noise.size
        np.testing.assert_allclose(result, 1 / noise.size, rtol=0, atol=1e-14)
    assert Fraction(receipt["cross_magnetic"]) == Fraction(9, 40)
    assert receipt["both"]["gain"] < receipt["first"]["gain"] / 3
    assert receipt["closed_only_penalty"] > 0


def test_unknown_age_bound(fixture):
    C = fixture[-1]
    old = r.ctx.prec
    try:
        r.ctx.prec = 159
        waves = {k: r.source.pulse(C, k) for k in (4, 7)}
        enclosure = r.receiver(C, waves, uniform=True)
        for step in range(4):
            exact = r.receiver(C, waves)
            for k in waves:
                assert all(
                    y.contains(x) for x, y in zip(exact[k], enclosure[k], strict=True)
                )
                cov, work, rows = waves[k]
                new = []
                for p, z in rows:
                    e = z[:15, :]
                    b = z[15:, :] - C.T * e / 3
                    new.append((p, (e + C * b / 3).col_join(b)))
                waves[k] = cov, work, new
    finally:
        r.ctx.prec = old
