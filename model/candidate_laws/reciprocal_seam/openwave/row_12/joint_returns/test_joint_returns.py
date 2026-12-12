"""Rebuild the grouped blade polynomial and challenge the material-only decoder."""

from fractions import Fraction as F
from itertools import product
import json

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_12.joint_returns import (
    joint_returns as j,
)


def polynomial(c, e):
    # Sum over unordered charge pairs instead of entries of the density matrix.
    gaps = [c, c + e, -e]
    first, second = [4, 1, 1], [-3, 3, -2]
    return -2 * sum(
        first[r] * second[s] * ((3 * gaps[r] == gaps[s]) - (3 * gaps[r] == -gaps[s]))
        for r, s in product(range(3), repeat=2)
    )


def test_all_collisions():
    tab = j.catalogue(3, -1)
    require_ratio = j.infer(-16, tab)
    assert require_ratio == F(1, 3)
    assert len(tab) == 15
    for t, value in tab.items():
        q = F(7, 13) if t == "other" else F(t)
        assert value == polynomial(q.numerator, q.denominator)
        if q != require_ratio:
            assert abs(value + 16) >= 8
    assert j.infer(16, tab) == F(-1, 3)
    with pytest.raises(ValueError, match="ambiguous"):
        j.infer(0, tab)


def test_receipt_and_mutations():
    saved = json.loads((j.HERE / "readings.json").read_bytes())
    rings = j.circuits(None)
    routes = {int(n): values for n, values in saved["routes_by_size"].items()}
    rows = saved["outcomes"]
    runs = [r["raw_cycle_words"] for _ in rings for r in rows]
    assert j.verify(runs, routes, rings)["outcomes"] == rows
    corrupt = list(runs)
    corrupt[0] = j.spectrum(3, -1, 1)
    with pytest.raises(ValueError, match="ambiguous"):
        j.verify(corrupt, routes, rings)
    corrupt = list(runs)
    corrupt[1] = j.spectrum(4, 1, 1)
    with pytest.raises(ValueError, match="held sign"):
        j.verify(corrupt, routes, rings)


def test_shortest_joint_discrimination():
    # No briefer return of the same two addresses separates 1/3 from
    # a generic ratio, even with an arbitrary joint terminal detector.
    for n in (5, 10):
        length = len(j.shortest(n, 3, -1))
        assert length == 4 * (n - 1)
        for k, m in product(range(-4, 5), repeat=2):
            bound = abs(k - m) + abs((n - 1) * k + m) + abs((n - 1) * m + k)
            if bound >= length:
                continue
            for t in (F(1, 3), F(7, 13)):
                words = j.spectrum(k, m, t)
                partition = tuple(words.index(x) for x in words)
                if t == F(1, 3):
                    target = partition
                else:
                    assert partition == target


def test_same_blade_detects_charge_difference():
    for q in product(range(4), repeat=5):
        values = j.split_test(q)
        assert [(x == 0) for x in values] == [x == y for x, y in zip(q, q[1:])]
    for i in (0, 1, 2, 4):
        q = [1, 1, 1, 0, -3]
        q[i] = 0
        with pytest.raises(ValueError, match="partition"):
            j.qualify(j.split_test(q))


def test_full_effects():
    """Independent 5x5 effects on the |letter, held letter> subspace."""
    import numpy as np

    saved = json.loads((j.HERE / "readings.json").read_text())

    def effects(d):
        v = np.ones((5, 1))
        w = 1j * np.array(d).reshape((5, 1))
        observable = w @ v.T + v @ w.conj().T
        out = [(5 * np.eye(5) + sign * observable) for sign in (1, -1)]
        assert all(np.linalg.eigvalsh(e).min() > 0 for e in out)
        return out  # common factor of ten retained

    def loop(words, left, right):
        same = np.equal.outer(words, words).astype(int)
        return [
            np.trace(same @ np.kron(x, y))
            for x, y in product(effects(left), effects(right))
        ]

    for item in saved["outcomes"]:
        assert loop(item["raw_cycle_words"], j.A, j.B) == item["pp_pm_mp_mm_over_2500"]
    words = saved["outcomes"][j.LAPS.index((1, 1))]["raw_cycle_words"]
    for blade, v in zip(j.BLADES, saved["one_lap_each_same_blade_over_625"]):
        assert loop(words, blade, blade) == [625 + v, 625 - v, 625 - v, 625 + v]
