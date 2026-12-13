"""Rank decomposition, local sign resolution and the occupied-contact control."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pytest

from ...runner import check
from . import rank_price as r

SAVED = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(r.read(), SAVED)


def test_integer_decomposition():
    # Arbitrary fixed exterior and cut weights. Check every charge ordering.
    field = np.array([3, -2, 0, 12, 4, 5, -9], int)
    weight = np.array([1, 3, 2, 1, 5, 4, 1], int)
    n = len(field) + 1
    j = np.arange(n - 1)
    for k in range(n + 1):
        for xs in combinations(range(n), k):
            z = field.copy()
            value = weight @ field**2
            for i, x in enumerate(xs, 1):
                z -= 4 * (x <= j)
                value += weight[x:] @ (16 * (2 * i - 1) - 8 * field[x:])
            assert weight @ z**2 == value
            for i, x in enumerate(xs, 1):
                if x == n - 1 or x + 1 in xs:
                    continue
                move = z + 4 * (j == x)
                delta = weight @ (move**2 - z**2)
                assert delta == 8 * weight[x] * (field[x] - 4 * i + 2)


def test_receiver_and_mark():
    rates = {
        row["companion"]: row["ports"]
        for row in SAVED["settings"]
        if row["offset"] == 0
    }
    assert rates[0][0] == pytest.approx(rates[20][0], abs=1e-13)
    assert rates[0][1] > 0.546 and rates[20][1] < 0.454
    # Trace out a copy of the hop. Its sign passes as half at either rank.
    law, pair = r.m.prepare(SAVED, 0)
    edge = law.edges.index(tuple(SAVED["reader"]))
    swap = law.swaps[edge]
    marked = {}
    for j in (0, 20):
        v = law.launch() * 0
        v[pair[tuple(sorted((j, 7)))]] = 1
        v = law.evolve(1, v)
        right = np.any(np.array(sorted(pair, key=pair.get)) == 8, axis=1)
        pieces = [v * right, v * ~right]
        p = float(np.vdot(pieces[0], pieces[0]).real)
        o = float(sum(np.linalg.norm(x - x[swap]) ** 2 for x in pieces) / 4)
        np.testing.assert_allclose([p, o], [rates[j][0], 0.5], atol=1e-12, rtol=0)
        marked[j] = [p, o]
    assert abs(float(r.train(marked)["chi"].mid)) < 1e-13
    for invalid in ([0.0, 0.5], [1.0, 0.9]):
        with pytest.raises(ValueError):
            r.decode(invalid)


def test_bound_and_contact():
    for k in ("bounds", "offset17_bounds"):
        low, high = SAVED[k]["chi"]
        assert low < 1 / 108 < high
    assert SAVED["bounds"]["chi"][1] - 1 / 108 < 0.00000232
    assert 6 in SAVED["layers"][1]
    budget = 20 * (21 * 0.0000371 + 4 * 0.000014)
    assert budget < 0.017
    z = SAVED["flight"]
    for name in ("predicted", "no_discount", "no_electric"):
        if name == "predicted":
            np.testing.assert_allclose(z[name], z["observed"], atol=1e-12, rtol=0)
        else:
            assert abs(z["observed"][-1] - z[name][-1]) > 2 * budget
    np.testing.assert_allclose(
        z["no_discount"][:3], z["observed"][:3], atol=1e-12, rtol=0
    )


def test_occupied_control_directly():
    from scipy.linalg import expm

    law, pair = r.m.prepare(SAVED, 0)
    col = law.launch() * 0
    col[pair[5, 7]] = 1
    mask = np.any(np.array(sorted(pair, key=pair.get)) == 7, axis=1)
    # Price each lower on the doubly occupied active bond as if alone.
    steps = []
    for active, bonds in zip(law.layers, SAVED["layers"], strict=True):
        h = law._generator(active)
        for k in bonds:
            i = pair[k, k + 1]
            h[i, i] += np.pi / 2
        steps.append(expm(-1j * h))
    forecast = SAVED["flight"]
    rates = []
    for t in range(1, 21):
        col = steps[(t - 1) % len(steps)] @ col
        if t in forecast["counts"]:
            rates.append(float(np.linalg.norm(col[mask]) ** 2))
    np.testing.assert_allclose(forecast["no_discount"], rates, atol=1e-12, rtol=0)
