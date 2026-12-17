"""Exact rank from the native words. Validate held predictions on fresh copies."""

import json
from math import sqrt

import numpy as np

from . import held_phase as m
from .test_untagged import path


def rank_mod(rows, prime=1009):
    table = np.array([[x % prime for x in r] for r in rows], dtype=np.int64)
    rank = 0
    for col in range(table.shape[1]):
        candidates = np.nonzero(table[rank:, col])[0]
        if not len(candidates):
            continue
        pivot = rank + candidates[0]
        table[[rank, pivot]] = table[[pivot, rank]]
        row = (table[rank] * pow(int(table[rank, col]), -1, prime)) % prime
        table[rank + 1 :] = (
            table[rank + 1 :] - table[rank + 1 :, col, None] * row
        ) % prime
        rank += 1
    return rank


def test_exact_rank():
    raw = json.loads(m.src.OUT.read_bytes())
    all_rows = []
    for order in m.WORDS:
        cols = []
        for k in (0, 1, 2, 3, 5):
            prefix = raw["words"][m.src.ROUTES[k // 3]] + [0, 2, 4, 6]
            cols.append(path(k % 3, prefix + list(map(int, order))))
        for i in range(8):
            p = [z[0][i] for z in cols]
            q = [z[1][i] for z in cols]
            all_rows.append(
                [x * x + y * y for x, y in zip(p, q, strict=True)]
                + [p[j] * p[k] + q[j] * q[k] for j in range(5) for k in range(j + 1, 5)]
                + [p[j] * q[k] - q[j] * p[k] for j in range(5) for k in range(j + 1, 5)]
            )
    assert rank_mod(all_rows) == 25
    for i in range(4):
        assert rank_mod(all_rows[: 8 * i] + all_rows[8 * i + 8 :]) == 22


def test_second_check_phase():
    columns = m.material.columns()
    effects = m.material.effects()[:, 1]
    data = {(mode, s): columns @ p @ columns.conj().T for mode, s, p in m.arms()}
    for s in (-1, 1):
        change = data["phase", s] - data["load", s]
        shift = np.trace(effects @ change, axis1=-2, axis2=-1)
        np.testing.assert_allclose(
            shift, s * np.array([7 / 1024, 21 / 8192]), atol=1e-13, rtol=0
        )


def test_operational_basis():
    frame, design = m.receivers()
    assert abs(np.linalg.svd(design, compute_uv=False)[-1] - 0.1713508443) < 1e-10
    # A separate coherent input drawn across the compressed support.
    vec = np.array([1, 2j, -1 + 1j, 2, -2j])
    vec = frame @ (vec / np.linalg.norm(vec))
    probs = np.array(
        [abs(m.src.echo.strip(tuple(map(int, w))) @ vec) ** 2 for w in m.WORDS]
    )
    effects = m.material.effects()
    weights, _ = m.weights(frame, design, effects)
    pred = m.forecast(probs * m.N, weights)
    truth = np.einsum("j,abjk,k->ab", vec.conj(), effects, vec)
    np.testing.assert_allclose(pred, truth, atol=1e-12, rtol=0)


def test_predictions_and_stops():
    record = json.loads(m.OUT.read_bytes())
    frame, design = m.receivers()
    score, terms = m.weights(frame, design, m.material.effects())
    scale = record["units"]
    assert record["per_setting"] == m.N
    assert record["orders"] == list(m.WORDS) and record["seed"] == m.SEED
    held = json.loads(m.HELD.read_bytes())
    by_arm = {}
    for b in record["banks"]:
        key = b["mode"], b["sign"]
        counts = np.array(b["counts"])
        assert (counts.sum(axis=1) == m.N).all()
        estimates = m.forecast(counts, score)
        by_arm[key] = b["wait"]
        for i, name in enumerate(("H", "Y")):
            r = b["wait"][name]
            y = estimates[i]
            np.testing.assert_allclose(
                y, np.array(r["predicted"]) / scale, atol=6e-11, rtol=0
            )
            n = r["starts"]
            truth = np.array(r["observed"]) / n
            if key[0] != "phase":
                check = next(
                    t
                    for t in held["banks"]
                    if t["observer"] == name and t["change"] == key[0]
                )
                sign = "plus" if key[1] > 0 else "minus"
                assert r["observed"] == check[sign + "_survivors"][1:]
                assert n == held["completed_per_sign"]
            assert max(abs(y - truth)) < 0.00002814
            assert np.all(abs(y - truth) < m.width(terms[i] + 1 / n))
            assert m.width(terms[i] + 1 / n).max() < 0.000104

    for mode, sign in (("load", -1), ("phase", 1), ("transfer", 1)):
        for i, name in enumerate(("H", "Y")):
            a = by_arm[mode, 1][name]
            b = by_arm[mode, -1][name]
            pred = (a["predicted"][18] - b["predicted"][19]) / scale
            assert abs(pred - record["contrast_19"][mode][i] / scale) < 2e-10
            assert pred * sign > m.width(terms[i, 18] + terms[i, 19]) + 2e-10
            n = a["starts"]
            assert b["starts"] == n
            x, y = a["observed"][18] / n, b["observed"][19] / n
            assert max(x, y) + m.width(1 / n) < 0.05
            # With both true survival probabilities below .05, bound the
            # difference of independent frequencies by Bernstein.
            radius = sqrt(2 * 0.1 * m.LOG / n) + 2 * m.LOG / (3 * n)
            assert (x - y) * sign > radius
