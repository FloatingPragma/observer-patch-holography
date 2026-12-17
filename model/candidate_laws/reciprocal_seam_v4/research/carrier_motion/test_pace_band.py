"""Blind turns, held signs and the exact low-band identity."""

from copy import deepcopy

import numpy as np
import pytest

from . import pace_band as b


def test_the_two_receivers_and_their_held_ranges():
    result = b.run()
    taps = b.t.load("pace_turns")
    again = b.generated()
    reference = b.t.load("pace_band")
    for p, r, q, old in zip(
        taps["panels"],
        again["panels"],
        result["panels"],
        reference["panels"],
        strict=True,
    ):
        assert p["receiver"] == r["receiver"]
        # The newly sampled signs need only pass the same bounds.
        assert b.infer(r)["adjacency"] == q["adjacency"] == old["adjacency"]
        assert q["max_seven_error"] < 0.00002
        assert q["held_13"][0] > 2.89 and q["held_13"][2] < 1.11
        assert max(q["max_one_and_two_errors"]) < 0.00032
        n = q["private_to_lean"]
        assert len(set(n)) == 12
        A = np.array(q["adjacency"])
        assert all(
            A[i, j] == b.incidence().has_edge(n[i], n[j]) for i, j in np.ndindex(12, 12)
        )
        X = np.array(q["positions"])
        T = np.asarray(q["squared_ranges"])
        np.testing.assert_allclose(
            T, np.linalg.norm(X[:, None] - X[None, :], axis=-1) ** 2, atol=1e-13
        )
        assert np.linalg.matrix_rank(X, tol=1e-9) == 3
        assert abs(T[7, 9] - 1) < 1e-12


def test_gram_and_both_branches_in_integer_arithmetic():
    for p in b.t.load("pace_turns")["panels"]:
        A = b.graph(p["one_pass"])
        B = b.graph(p["double_pass"])
        I = np.eye(12, dtype=int)
        J = 1 - I - A - B
        # 5 G = X + sqrt(5) Y. The one-turn average acts by
        # (1+sqrt(5))/6 on every measured column.
        X = 5 * (I - J)
        Y = A - B
        assert np.array_equal(X @ X + 5 * Y @ Y, 20 * X)
        assert np.array_equal(X @ Y + Y @ X, 20 * Y)
        assert X.trace() == 60 and Y.trace() == 0
        assert np.array_equal(A @ X, 5 * Y) and np.array_equal(A @ Y, X)
        assert np.array_equal(B @ X, -5 * Y) and np.array_equal(B @ Y, -X)
        faster = X - np.sqrt(5) * Y
        np.testing.assert_allclose((X + np.sqrt(5) * Y) @ faster, 0, atol=1e-13)


def test_interchanging_turns_and_changing_only_one_arm():
    q = b.t.load("pace_turns")["panels"][0]
    swapped = deepcopy(q)
    swapped["one_pass"], swapped["double_pass"] = q["double_pass"], q["one_pass"]
    with pytest.raises(ValueError, match="signed band"):
        b.infer(swapped)
    reversed_link = deepcopy(q)
    reversed_link["sends"][8] = not q["sends"][8]
    with pytest.raises(ValueError, match="Cycle"):
        b.infer(reversed_link)
