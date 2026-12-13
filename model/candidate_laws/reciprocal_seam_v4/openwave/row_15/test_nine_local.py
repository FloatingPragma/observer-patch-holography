"""Verify the two local inversions, the colour comparison, and their scope."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import nine_local as loc

DATA = json.loads(Path(loc.__file__).with_suffix(".json").read_bytes())
NATIVE = json.loads(Path(loc.nn.__file__).with_suffix(".json").read_bytes())


def test_full_replay():
    loc.verify(loc.read(), DATA)


def test_colour_identity_and_sharp_control():
    # Integer, unnormalized product determinants spanning the calibrated singlet.
    _, words = loc.nn.lift()

    def eps(cols):
        a, b, c = words[:, cols].T
        return (b - a) * (c - a) * (c - b) // 2

    v = []
    for pair in combinations(range(1, 6), 2):
        triple = [0, *pair]
        v.append(eps(triple) * eps(sorted(set(range(6)) - set(triple))))
    w = np.column_stack(v)
    assert np.linalg.matrix_rank(w) == 5
    even = w.copy()
    for i in range(5):
        swap = words.copy()
        swap[:, [i, i + 1]] = words[:, [i + 1, i]]
        lookup = {tuple(row): j for j, row in enumerate(words)}
        ix = [lookup[tuple(row)] for row in swap]
        same = words[:, i] == words[:, i + 1]
        assert np.array_equal(w.T @ (w + w[ix]), 4 * w[same].T @ w[same])
        if i in (0, 3):
            assert np.array_equal(w[ix, 0], -w[:, 0])
            even = even + even[ix]
    assert np.any(even)
    # CC on both active contacts of A. Only the joint signs change.
    for i in (0, 3):
        swap = words.copy()
        swap[:, [i, i + 1]] = words[:, [i + 1, i]]
        assert np.array_equal(even[[lookup[tuple(row)] for row in swap]], even)


def test_inverse_on_all_coherences():
    keys = {
        tuple(k)
        for row in DATA["stops"]
        for b in row["bonds"].values()
        for k in b["keys"]
    }
    for key in keys:
        left, a, b = key
        gate = np.pi / 4 * np.array([[1, -1], [-1, 1]])
        reports = list(np.eye(2)[:, :, None] * np.eye(2)[:, None, :])
        for shift, turn in [(0, 0), (0, np.pi / 5), (-1, 0)]:
            words = np.array([a, b])
            u = expm(-1j * (gate + np.diag((words + left + shift) ** 2 / 108)))
            first = u[0] * np.exp(1j * turn * words)
            reports.append(np.outer(first.conj(), first))
        for method, index in [("pulse", 3), ("field", 4)]:
            effect = np.einsum(
                "j,jkl->kl",
                loc.weights(key, method),
                np.array(reports)[[0, 1, 2, index]],
            )
            np.testing.assert_allclose(effect, gate * 2 / np.pi, rtol=0, atol=2e-13)


def test_duration_and_bounds():
    for method, budget in [("pulse", 600), ("field", 14224)]:
        cost = np.zeros((2, 3))
        err = 0
        lengths = 0
        for row, ref in zip(DATA["stops"], NATIVE["stops"], strict=True):
            cost[:, 0] += np.array(row["square"]).sum(1) / (108 * loc.UNIT)
            err += 9 / 108
            span = np.array([9 * 36 / 108, 0.0, 0.0])
            for j, bond in enumerate(row["bonds"].values()):
                probs, scale = loc.recover(bond, method)
                np.testing.assert_allclose(
                    probs,
                    np.array(ref["odd"])[:2, j] / NATIVE["unit"],
                    rtol=0,
                    atol=1e-9,
                )
                err += np.pi / 2 * scale
                cc = (
                    np.array([col["colour"] for col in bond["columns"]]) @ [1, -2]
                ) / loc.UNIT
                cost[:, 1] += np.pi / 2 * cc
                cost[:, 2] += np.pi / 2 * (probs - cc)
                w = np.array([loc.weights(k, method) for k in bond["keys"]])
                for i, scores in enumerate(
                    [
                        np.r_[w[:, :2].ravel(), 0, -1, 1],
                        np.r_[w[:, 2], 0],
                        np.r_[w[:, 3], 0],
                    ]
                ):
                    span[i] += np.pi / 2 * np.ptp(scores)
            lengths += span @ span
        assert err < budget
        if method == "pulse":
            assert lengths < 884
            assert 2 * np.exp(-150000 * 0.18**2 / 884) < 0.01
        assert cost[0, 0] < cost[1, 0]
        assert cost[0].sum() - cost[1].sum() > 0.1897
        np.testing.assert_allclose(
            cost,
            [
                [0.80956025, 1.21708145, 1.12653786],
                [0.99136578, 1.12059911, 0.85151048],
            ],
            atol=1e-8,
            rtol=0,
        )
        np.testing.assert_allclose(
            cost.sum(1),
            np.array(NATIVE["duration"][:2]) / NATIVE["unit"],
            rtol=0,
            atol=1e-9,
        )
