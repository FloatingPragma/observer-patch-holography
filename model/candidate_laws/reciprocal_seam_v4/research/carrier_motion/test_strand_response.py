"""Independent path and operator checks on the five-holder strict release."""

import json
from itertools import product

import numpy as np
from scipy.linalg import expm

from . import strand_response as r


def test_replay():
    rec = json.loads((r.born.HERE / "strand_response.json").read_text())
    obs = r.report()
    for key in ("history", "joint_exchange", "one_contrast", "reverse"):
        assert rec[key] == obs[key]
    assert obs["crossing_probability"] > 0.2499
    assert rec["price_check"] == obs["price_check"]
    assert obs["price_check"]["left_sum_lower"] > 1.0017
    assert obs["price_check"]["right_sum_upper"] < 0.9982
    assert abs(obs["height_shift"] - 0.80277150548) < 1e-10
    for row in rec["joint_exchange"]:
        assert row["recovered_joint"] == row["held_joint"]
        assert row["forecast_E_at_three"] == row["held_E_at_three"]
        assert row["error_at_1e_minus_5"] < 0.00076


def test_history_collisions():
    # Enumerate both AD colour orders and both weak orders after
    # stop one. The last CD acts disjointly from the measured A.
    paths = {}
    for a, b, x, y, z, h, l in product(range(2), repeat=7):
        u, v = (2, 3)[:: 1 - 2 * a]
        i, j = (4, 5)[:: 1 - 2 * b]
        row = [u, i, j, v, 1]
        for edge, swap in zip([0, 2, 3, 1, 0], [x, y, z, h, l], strict=True):
            if swap:
                row[edge], row[edge + 1] = row[edge + 1], row[edge]
        if row[0] in (4, 5):
            paths.setdefault(tuple(row), []).append((a, b, x, y, z, h, l))
    count = 0
    for final, items in paths.items():
        if len({x[0] for x in items}) == 1:
            continue
        count += 1
        a = int(final[1] == 3)
        b = int(final[0] == 5)
        z = int(final[3] == 1)
        assert set(items) == {
            (a, b, 0, 1, z, 0, 1),
            (a, b, 1, 1, z, 0, 0),
            (1 - a, b, 1, 1, z, 1, 0),
        }
    assert count == 8


def operators(no_cost=False):
    sec, W = r.sector()
    V = np.eye(len(W), dtype=complex)
    U = []
    for group in sec.layers:
        h = sec._generator(group)
        if no_cost:
            h -= np.diag(sec.electric)
        U.append(expm(-1j * h))
    steps = [V]
    for n in range(15):
        V = U[n % 3] @ V
        steps.append(V)
    # Columns span *all* signed weak preparations at BC. Reordering
    # D and A changes only two columns, never a charge.
    k = [
        np.flatnonzero(np.all(W == [a, i, j, d, 1], axis=1)).item()
        for a, d in [(2, 3), (3, 2)]
        for i, j in [(4, 5), (5, 4)]
    ]
    return W, np.array(steps)[:, :, k]


def observed(W, U, n, m, arm, vector):
    y = U[n] @ vector
    return np.sum(abs(y[W[:, m] == arm]) ** 2)


def test_all_order_effects():
    receipt = r.born.HERE / "strand_response.json"
    results = json.loads(receipt.read_text())
    W, U = operators()
    for item in results["joint_exchange"]:
        arm = 5 if item["charge"] == -3 else 4
        k = W[:, 0] == arm
        j = k & (W[:, 3] == 9 - arm)
        factor = item["factor"]
        plus = (U[:, :, :2] + U[:, :, 2:]) / np.sqrt(2)
        minus = (U[:, :, :2] - U[:, :, 2:]) / np.sqrt(2)

        def compare(T, mask, step):
            return T[step, mask].conj().T @ T[step, mask]

        cross = compare(U[:, :, :2], j, 2)
        np.testing.assert_allclose(cross, compare(plus, j, 2), atol=1e-13, rtol=0)
        np.testing.assert_allclose(
            compare(plus, k, 5) - compare(minus, k, 5),
            factor * cross,
            atol=1e-13,
            rtol=0,
        )
        # A relative quarter turn and classical order erasure are
        # indistinguishable on either charge reading.
        quarter = (U[:, :, :2] + 1j * U[:, :, 2:]) / np.sqrt(2)
        np.testing.assert_allclose(
            compare(quarter, k, 5), compare(U[:, :, :2], k, 5), atol=1e-13, rtol=0
        )
    psi = np.array([1, -1, 0, 0]) / np.sqrt(2)
    for n, record in enumerate(results["history"]):
        for t, m, h in [
            ("A5", 0, 5),
            ("A4", 0, 4),
            ("E5", 4, 5),
            ("E4", 4, 4),
            ("E2", 4, 2),
        ]:
            assert abs(observed(W, U, n, m, h, psi) - record[t]["sharp"]) < 1e-12


def test_price_removal():
    W, U = operators(no_cost=True)
    for arm in [4, 5]:
        k = W[:, 0] == arm
        block = U[5, k]
        np.testing.assert_allclose(block[:, :2].conj().T @ block[:, 2:], 0, atol=1e-13)
    # Exchange still moves both weak labels across the two contacts.
    q = (W[:, 0] >= 4) & (W[:, 3] >= 4)
    assert (
        abs(np.linalg.norm(U[2, q] @ np.array([1, -1, 0, 0]) / np.sqrt(2)) ** 2 - 0.25)
        < 1e-12
    )
