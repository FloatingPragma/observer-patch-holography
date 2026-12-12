"""Bounded checks of equality constraints and their reference assumptions."""

from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

from sympy import Matrix, diag, kronecker_product

V, U, L, D = 0, 4, 5, 6
STOCKS = range(7)
LOAD = (0, 1, 1, 1, 1, 1, 2)
WHOLE = (0, 1, 1, 1, 0, -3, -3)
QUARTER = (0, 4, 4, 4, -3, -9, -12)  # Four times the response.
COEFF = ((0, 0, 0), (1, 0, 0), (1, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 1, 1))


def total(q, word):
    return sum(q[i] for i in word)


def test_three_sites():
    rows = []
    for w in product(STOCKS, repeat=3):
        coeff = tuple(map(sum, zip(*(COEFF[i] for i in w), strict=True)))
        rows.append((total(WHOLE, w), total(LOAD, w), total(QUARTER, w), coeff))
    same = cross = 0
    for (x, n, p, a), (y, m, q, b) in product(rows, repeat=2):
        if n == m:
            assert (x == y) == (p == q)
        if x == y:
            assert tuple(i - j for i, j in zip(a, b)) == (0, n - m, 0)
            same += int(n == m)
            cross += int(n != m)
    assert (same, cross) == (6961, 8656)
    a, b = (1, 2, 3, L), (U, U, U, U)
    assert total(LOAD, a) == total(LOAD, b) == 4
    assert total(WHOLE, a) == total(WHOLE, b) == 0
    assert total(QUARTER, a) - total(QUARTER, b) == 15


def test_vacant_leaves_and_correlated_spectators():
    data = json.loads(Path(__file__).with_name("records.json").read_text())
    run = data["runs"]["level2"]
    assert (
        run["manifest_sha256"]
        == "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594"
    )
    homes = run["path"]["home_records"]
    assert set(homes) == {"112", "113", "115"}
    for i, peers in {"112": {115}, "113": {115}, "115": {112, 113}}.items():
        r = homes[i]
        assert {
            peer for peer, k in zip(r["peers"], r["receipts"]) if k >> 4 == 0
        } == peers
    # 112, 113 and 115. Residual need not be zero, even at the vacancy.
    for u in (0, -3, -1, F(-3, 4), F(-3, 2), 4):
        q = (0, 1, 1, 1, u, -3 - u, -3)
        for x, y in product(range(1, 6), repeat=2):
            labels = [x, y, V]
            spectator = (7 - q[x], -2 - q[y], 3)
            edges = [5, 6]

            def residual():
                return tuple(
                    f - q[i] - b
                    for f, i, b in zip((*edges, -sum(edges)), labels, spectator)
                )

            start = residual()
            differences = []
            for leaf in (0, 1):
                for _ in range(2):
                    labels[leaf], labels[2] = labels[2], labels[leaf]
                    delta = q[labels[leaf]] - q[labels[2]]
                    edges[leaf] += delta
                    assert residual() == start
                    if labels[leaf] == V:
                        differences.append(-delta)
                assert edges == [5, 6]
            assert differences == [q[x], q[y]]
            if (x < U) == (y < U) and sum(differences) == 0:
                assert {q[U], q[L]} == {0, -3}


def test_hidden_charge_factor():
    # Two nonorthogonal references in one eigenspace and a reference
    # in another eigenspace with the same visible marginal as the first.
    zero, one = diag(1, 0), diag(0, 1)
    plus = Matrix([[1, 1], [1, 1]]) / 2
    charge = kronecker_product(diag(1, 1), diag(5, 8))
    a, b, c = [
        kronecker_product(x, y) for x, y in ((zero, zero), (plus, zero), (zero, one))
    ]
    assert charge * a == 5 * a and charge * b == 5 * b and charge * c == 8 * c
    assert (a * b).trace() == F(1, 2)
    assert (a * c).trace() == (b * c).trace() == 0

    def visible(m):
        return Matrix(2, 2, lambda i, j: sum(m[2 * i + h, 2 * j + h] for h in range(2)))

    assert visible(a) == visible(c) == zero
