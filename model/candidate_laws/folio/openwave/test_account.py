"""Independent controls for the Folio local account comparison."""

import pytest

from . import account


def test_graph_and_delivered_account():
    report = account.verify()
    assert report["structure"] == dict(
        holders=239,
        edges=1428,
        minimum_choices=11,
        minimum_common=2,
        sink_edges=12,
    )
    assert report["seed"] == 202612220042
    assert report["example"] == dict(
        payments=39,
        attempts=40,
        rank_mismatches=13,
        first_payment=32,
        visits=[
            [44, 105, 0, 15, 1, 1],
            [105, 44, 0, 15, 1, 1],
            [44, 31, 1, 11, 2, 2],
            [31, 55, 0, 15, 1, 1],
        ],
    )


def test_arbitrary_bounce_count():
    # Keep the receiving rank fixed. The sender may bounce off another
    # holder an arbitrary number of times before paying this recipient.
    for r in (1, 7, 10**6):
        assert account.residual(lambda b, k: 17 + 3 * b, r, 0, 0) == 0
        assert account.residual(lambda b, k: (144 + k) * b, r, 0, 0) == -r


def test_missing_triangles_allow_two_amounts():
    # A square with a debt at an extra leaf. The two colours alternate.
    graph = [[1, 3, 4], [0, 2], [1, 3], [0, 2], [0]]
    with pytest.raises(AssertionError):
        account.structure(graph, 0, 4)
    colour = [1, -1, 1, -1, -1]

    def value(i, b, k):
        return (2 - colour[i]) * b - 2 * colour[i] * k

    losses = set()
    for i in range(4):
        for j in graph[i]:
            for k, ell in ((0, 0), (3, 0), (6, 4)):
                before = -int(j == 4)
                loss = value(i, 1, k) - value(i, 0, k + 1)
                assert loss == value(j, before + 1, ell) - value(j, before, ell)
                losses.add(loss)
    assert losses == {1, 3}
