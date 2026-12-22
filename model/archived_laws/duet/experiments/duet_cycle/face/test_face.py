"""Blind recovery, an independent observation model and the ambiguity below five listeners."""

import gzip
from itertools import product
import json

import numpy as np
import pytest

from . import execute, certify, forecast, recover
from ..echoes import distances


def test_sign_certificate_and_continuous_inverse():
    rng = np.random.default_rng(224)
    for i in range(5):
        for (low, high), sign in zip(certify.enclose(i), recover.SIGNS, strict=True):
            assert min(low * int(sign), high * int(sign)) > 0
    for x in [
        np.full(20, 0.894),
        np.full(20, 0.954),
        *rng.uniform(0.895, 0.953, (60, 20)),
    ]:
        a = np.array([recover.amplitude(x, n) for n in recover.SIZES]).T
        np.testing.assert_allclose(recover.continuous(a**2), x, rtol=0, atol=2e-12)
    with pytest.raises(ValueError):
        recover.continuous(np.ones((5, 4)))


def test_radial_polynomials_and_rank():
    a = np.rint((recover.contact() + np.eye(20)) * 3).astype(int)
    dist = np.array([[distances(i)[j] for j in range(20)] for i in range(20)])
    shells = [(dist == r).astype(int) for r in range(6)]
    for index, shell in enumerate(shells):
        combined = a @ shell
        for r in range(6):
            row = np.unique(combined[dist == r])
            assert len(row) == 1
            if r == index + 1:
                assert row[0] > 0
            elif r > index + 1:
                assert row[0] == 0
    # 3, sqrt(5), 1, 0, -2, -sqrt(5). This integer matrix
    # vanishes off the eigenvalue one and equals 24 there.
    eye = np.eye(20, dtype=int)
    proj = (a - 3 * eye) @ (a @ a - 5 * eye) @ a @ (a + 2 * eye)
    assert np.array_equal(a @ proj, proj)
    assert np.array_equal(proj @ proj, 24 * proj)
    assert np.trace(proj) == 5 * 24


def steps(hex_bytes):
    it = iter(bytes.fromhex(hex_bytes))
    n = 0
    for mask in it:
        assert 0 <= mask <= 3
        if mask == 3:
            assert next(it) == 1
            n += 1
    return n


def truth(record):
    # Derive rates from delivered strict and transfer reports after inference.
    prices = np.zeros(20, int)
    prices[5] = 1
    for (a, b, _), contact in zip(record["edges"], record["contacts"], strict=True):
        assert contact[0] == "strict" and sorted(contact[1:3]) == [a, b]
        assert contact[4][-1][-2:] == [4, 4]
        assert contact[5][:4] == [1, 1, 7, 7] and abs(contact[5][4]) == 1
        prices[[a, b]] += 2
    for i, j, bills in record["moves"]:
        assert steps(bills) == distances(i)[j]
        prices[i] -= 1
        prices[j] += 1
    return prices


def test_survey_and_predictions():
    digest, results = forecast.report()
    assert digest == "b26e5ed3ffb15c30e48ecaea99f481479eba7cd9df6371c5962ba6588057e688"
    records = json.loads(gzip.decompress(execute.ARCHIVE.read_bytes()))
    assert len(records) == 3
    for index, (record, choices) in enumerate(zip(records, results, strict=True)):
        ((profile, bad_clock, bad_paid, bad_control, gain),) = choices
        assert profile == truth(record).tolist()
        assert bad_clock == bad_paid == 0
        assert bad_control == (13, 8, 10)[index]
        assert gain == pytest.approx(
            (401.23937, 212.37289, 340.01228)[index], abs=0.0001
        )
        for h, row in enumerate(record["survey"]):
            for (hist, digest), k, n in zip(
                row, record["returns"][h], execute.SIZES.values(), strict=True
            ):
                assert (
                    len(hist) == 40
                    and min(hist) >= 0
                    and hist[h] == k
                    and sum(hist) == n
                )
                assert len(bytes.fromhex(digest)) == 32
        for (h, n), (delivery, results_hex, bills) in zip(
            product(range(5, 20), execute.STOPS), record["paid"], strict=True
        ):
            assert steps(delivery) == distances(5)[h]
            d = distances(h)
            assert steps(bills) == sum(d[k % 20] for k in bytes.fromhex(results_hex))


def test_independent_paid_solver_and_full_setup():
    rng = np.random.default_rng([20261222, 224, 1])
    sim, record = execute.prepare(rng)
    residual = truth(json.loads(json.dumps(record))).astype(float)
    residual[5] -= 1
    prediction = forecast.paid(residual)
    for h in range(5, 20):
        execute.transfer(sim, 5, h, rng)
        sim.debit(1, h)
        direct = execute.response(sim, h, execute.STOPS)
        np.testing.assert_allclose(
            prediction[h - 5], [direct[n][h] for n in execute.STOPS], rtol=0, atol=1e-11
        )
        sim.deposit(h)
        execute.transfer(sim, h, 5, rng)


def test_light_replay(monkeypatch):
    sizes = {n: 128 for n in execute.SIZES}
    monkeypatch.setattr(execute, "SIZES", sizes)
    monkeypatch.setattr(execute, "TRIALS", 2)
    s, r = execute.opening(4)
    for h, row in enumerate(r["survey"]):
        assert all(sum(a) == 128 for a, _ in row)
    assert len(execute.paid((s, 4, 18, 17))[1]) == 4
