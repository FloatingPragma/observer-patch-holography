"""Independently count the reference imitations and the failed tests."""

from fractions import Fraction as F
from itertools import combinations
import json

import numpy as np

from . import study


def test_report():
    data = study.run()
    assert data == json.loads((study.HERE / "result.json").read_text())
    assert data["three_questions"] == {"3": 204, "6": 4, "9": 12}
    assert [x["zero_trials"] for x in data["settings"]] == [40, 26]
    for col, mean in [("two", 2), ("four", 4)]:
        assert (
            sum(F(r[col]) * r["weight"] for r in data["labels"]) == mean * 15 * 729 * 8
        )
    assert {
        (r["two"], r["four"]): r["aliases"] for r in data["labels"] if r["aliases"]
    } == {("1", "3"): 144, ("3/2", "9/2"): 48}


def test_minimum_and_aliases_without_integer_lift():
    cols = study.C
    ops = []
    for i, j in study.PAIRS:
        d = (cols[:, i] == cols[:, j]).astype(int)
        ops.append(np.diag(d))
        for k in range(3):
            f = np.exp(
                2j * np.pi / 3 * (cols @ cols.T + k * (cols**2).sum(1)[:, None])
            ) / np.sqrt(27)
            ops.append((f * d) @ f.conj().T)
    for group in combinations(ops, 3):
        assert np.linalg.matrix_rank(sum(group), tol=1e-9) <= 24
    assert np.linalg.matrix_rank(ops[0] + ops[1] + ops[4] + ops[5], tol=1e-9) == 26
    pair = sum(ops[1::4]) + sum(ops[0::4])
    full = sum(ops)
    charge = np.prod(np.where(cols == 1, -1, 1), axis=1)
    counts = {}
    for matches in study.ref.PAIRS:
        coordinates = study.ref.outcomes(matches)
        v = (
            coordinates[..., 0] + np.exp(2j * np.pi / 3) * coordinates[..., 1]
        ) * charge
        norm = (abs(v) ** 2).sum(axis=1)
        mask = norm > 1e-8

        def read(op):
            return np.rint(
                6 * (v.conj() * (v @ op.T)).real.sum(1)[mask] / norm[mask]
            ).astype(int)

        for x in zip(read(pair), read(full), strict=True):
            counts[x] = counts.get(x, 0) + 1
    labels = json.loads((study.HERE / "result.json").read_bytes())["labels"]
    assert {(6 * F(r["two"]), 6 * F(r["four"])): r["labels"] for r in labels} == counts
