"""Physical bin integration and direct late launches with no assumed phase."""

from fractions import Fraction as F
import json

import numpy as np
import pytest
from scipy.special import ndtr

from . import read as r
from ..test_joint import direct


@pytest.fixture(scope="module")
def receipt():
    return json.loads((r.HERE / "readings.json").read_text())


def test_exact(receipt):
    assert json.loads(json.dumps(r.run())) == receipt


def test_moments_and_minimum(receipt):
    dist = np.array(
        list(map(lambda s: float(F(s)), receipt["filtered"]["delay_probabilities"]))
    )
    assert min(dist) > 0 and abs(sum(dist) - 1) < 1e-14
    for k in (4, 7):
        theta = np.arccos(1 - k / 18)
        for order in range(1, 5):
            assert abs(dist @ np.exp(2j * order * theta * np.arange(17))) < 1e-13
    # No distribution on fewer consecutive delays can annihilate all 16 constraints.
    points = [
        np.exp(2j * h * np.arccos(1 - k / 18)) for k in r.K for h in range(-4, 5) if h
    ]
    assert np.linalg.matrix_rank(np.vander(points)) == 16


def chars(p, keys):
    y, z = np.indices(p.shape)
    return np.array(
        [
            np.sum(p * np.cos(2 * np.pi * i * y / 197) * (-1.0) ** (j * z))
            for i, j in keys
        ]
    )


def test_wrong_sign(monkeypatch, receipt):
    f = r.S.fixture()
    old = json.loads((r.j.HERE / "readings.json").read_text())
    seed = r.S.seed
    B = direct(f, 7)

    def later(k):
        vec, ages, p = seed(k)
        return vec, tuple(n + 1 for n in ages), p

    monkeypatch.setattr(r.S, "seed", later)
    A = direct(f, 4)
    for name in ("first", "both"):
        reader = old[name]
        price = chars(A - B, reader["characters"]) @ reader["energy_reader"]
        assert price < 0
        assert (
            abs(
                price - receipt["net"] - receipt["control"]["false_price_changes"][name]
            )
            < 1e-12
        )
    w = receipt["simultaneous"]
    result = chars(A - B, w["characters"]) @ np.array(w["gain_in_hundredths"]) / 100
    assert abs(result - receipt["net"]) < 2 * float(w["bank_error"])


def test_unknown_initial_ages(receipt):
    """Advance every orientation by a different count, then read the delayed registers."""
    c = np.array(r.S.fixture()[-1], float)
    G = c.T @ c
    eigen, u = np.linalg.eigh(G)
    L = np.array([[1, 0, 0], [1, -1, 0]])
    v = 9 * L @ u @ np.diag(eigen * np.sqrt(eigen / (1 - eigen / 36))) @ u.T @ L.T
    sx = np.sqrt(v[0, 0])
    slope = v[1, 0] / v[0, 0]
    sy = np.sqrt(v[1, 1] - slope * v[1, 0])
    n = np.arange(-480, 481)
    t, b = np.polynomial.legendre.leggauss(4)
    x = (n[:, None] + t / 2) / 3

    def read(y, z):
        p = np.exp(-0.5 * ((x - y) / sx) ** 2) * b / (sx * np.sqrt(2 * np.pi) * 6)
        mean = z + slope * (x - y)
        bit0 = sum(
            ndtr(((2 * i + 0.5) * 119 / 9 - mean) / sy)
            - ndtr(((2 * i - 0.5) * 119 / 9 - mean) / sy)
            for i in range(-11, 12)
        )
        return np.stack(
            [np.bincount(n % 197, weights=(p * q).sum(1)) for q in (bit0, 1 - bit0)],
            axis=1,
        )

    base = read(0, 0)
    filtered = receipt["filtered"]
    p = list(map(F, filtered["delay_probabilities"]))
    for k in r.K:
        shifts = np.zeros_like(base)
        vectors = r.S.seed(k)[0]
        for vec, age in zip(vectors, [37, 109, 211]):
            e = c @ np.array(vec, float).ravel()
            h = np.zeros(3)
            for i in range(age + len(p)):
                h -= c.T @ e / 3
                e += c @ h / 3
                if i >= age:
                    # All measured characters are even under reversal of both signs.
                    shifts += (
                        float(p[i - age] * r.S.LIVE[k])
                        / (4 * len(vectors))
                        * (read(*(L @ c.T @ e)) - base)
                    )
        target = float(r.S.pulse(r.S.fixture()[-1], k)[1]) * r.S.clock(k) / 4
        for name in ("first", "both"):
            reader = filtered[name]
            assert abs(
                chars(shifts, reader["characters"]) @ reader["gains"] - target
            ) < float(reader["bank_error"])


def test_raw_unknown_orientations(receipt):
    """Five detector delays undo distinct ages before taking either loop square."""
    c = np.array(r.S.fixture()[-1], float)
    p = list(map(F, receipt["raw"]["delay_probabilities"]))
    out = np.zeros(2)
    for k, sign in [(4, 1), (7, -1)]:
        seed = r.S.seed(k)[0]
        for vec, age in zip(seed, (183, 7, 112)):
            e = c @ np.array(vec, float).ravel()
            h = np.zeros(3)
            for i in range(age + len(p)):
                h -= c.T @ e / 3
                e += c @ h / 3
                if i >= age:
                    x, y, _ = c.T @ e
                    out += (
                        sign
                        * float(p[i - age] * r.S.LIVE[k])
                        / (4 * len(seed))
                        * np.array([x * x, (x - y) ** 2])
                    )
    np.testing.assert_allclose(out, [-9 / 20, -63 / 20], atol=1e-12, rtol=0)
