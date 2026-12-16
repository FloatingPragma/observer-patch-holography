"""Irregular schedules on all words, plus the 200-holder prediction."""

from itertools import permutations
import json

import numpy as np
import pytest

from ...dynamics import Sector
from . import priority_action as p


def test_every_order_on_five_slots():
    n = 5
    for order in permutations(range(n - 1)):
        s = Sector(
            [(j, j + 1) for j in order], {0: 5, 1: 2, 2: 1, 3: 1, 4: 1}, [-2] * (n - 1)
        )
        layers = [[order[j] for j in layer] for layer in s.layers]
        x = p.facing(layers, n)
        u = np.eye(len(s.words), dtype=complex)
        for step in s.layers:
            for j in step:
                u = (u + 1j * u[s.swaps[j]]) / (1 + 1j)
        for colour in (2, 5):
            sites = np.array([word.index(colour) for word in s.words])
            q = np.diag(x[sites]).astype(complex)
            for i, word in enumerate(s.words):
                a = word.index(colour)
                for b in range(a + 1, n):
                    y = list(word)
                    y[a], y[b] = y[b], y[a]
                    k = s.words.index(tuple(y))
                    q[i, k], q[k, i] = -0.5j, 0.5j
            endpoints = np.diag(
                np.where(sites == 0, 1, np.where(sites == n - 1, -1, 0))
            )
            # Endpoint readings taken at the terminal stop.
            np.testing.assert_array_equal(u.conj().T @ (q - endpoints) @ u, q)


def test_replay_and_wrong_calendar():
    trial = p.report()
    wide = json.loads(p.w.OUT.read_text())
    assert wide["manifest"] == trial["manifest"]
    shifts = next(
        row["raw"] for row in wide["trials"] if row["cells"] == 22 and row["phase"] == 1
    )
    saved = json.loads(p.OUT.read_text())
    for row, old in zip(trial["rows"], saved["rows"], strict=True):
        for key, value in row.items():
            np.testing.assert_allclose(value, old[key], atol=1e-11, rtol=0)
        t = row["sweep"]
        assert row["raw_displacement"] == pytest.approx(shifts[t], abs=1e-11)
        c = row["order_current"]
        np.testing.assert_allclose(row["gains"], [-c, c], rtol=0, atol=1e-13)
        assert row["minimum"] <= row["crossed"] <= trial["occupied"] - row["minimum"]
        if t:
            assert abs(sum(row["wrong_calendar"])) > 0.002
    a, b = trial["rows"][2:4]
    assert a["sweep"] == 40 and b["sweep"] == 41
    assert a["gains"][0] > b["gains"][0] > 0
    assert a["raw_displacement"] < b["raw_displacement"]
    assert (abs(a["gains"][1]) - 0.0001) ** 2 / (trial["occupied"] + 0.001) > 0.000106
