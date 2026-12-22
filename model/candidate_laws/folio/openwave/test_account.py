"""Independent controls for the Folio local account comparison."""

from fractions import Fraction
from math import log, sqrt

import pytest

from . import account
from .. import candidate
from model.executable_model.carrier import federation


def test_graph_and_delivered_account():
    report = account.verify()
    assert report["structure"] == dict(
        holders=239,
        edges=1428,
        minimum_choices=11,
        minimum_common=2,
        minimum_hub_triples=56,
        sink_edges=12,
    )
    assert report["seed"] == 202612220042
    example = report["example"]
    result = example.pop("rectangle")
    assert example == dict(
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
    assert result["ranks"] == [[1, 1], [1, 2], [2, 1], [2, 2]]

    def mixed(store):
        a, b = 145 / 144, 146 / 144
        return store(b, b) - store(a, b) - store(b, a) + store(a, a)

    assert mixed(lambda x, y: x * x + 2 * y) == pytest.approx(0, abs=1e-15)
    directed = mixed(lambda x, y: x * log(x / y) - x + y)
    squared = mixed(lambda x, y: (log(x) - log(y)) ** 2 / 2)
    root = mixed(lambda x, y: 2 * (sqrt(x) - sqrt(y)) ** 2)
    symmetric = mixed(lambda x, y: (x - y) * log(x / y) / 2)
    assert directed == pytest.approx(result["directed"], abs=1e-15)
    assert squared == pytest.approx(result["half_squared"], abs=1e-15)
    assert root == pytest.approx(result["root"], abs=1e-15)
    assert symmetric == pytest.approx(result["symmetric"], abs=1e-15)
    assert directed < root < squared < 0
    assert symmetric == pytest.approx(directed, abs=1e-15)
    assert len(result["totals"]) == 4
    stopped = report["stopped"]
    assert stopped["sample"] == 256
    assert stopped["payments"] == 79348 and stopped["total"] == 462739
    assert stopped["mean"] == -13349 / 256
    assert stopped["observed_se"] == pytest.approx(18.7443364)
    assert stopped["model_se"] == pytest.approx(16.4394329)
    assert Fraction(stopped["theory"]["mean_steps"]) == Fraction(
        135504250496, 441671815
    )


def test_conditional_cost_and_curvature():
    # Vary the sender's rank with the receiver rank fixed. The mixed
    # difference must remain fixed under conditional mean conservation.
    def mixed(store, k):
        a, b, h = 1 + k / 144, 1 + 1 / 144, 1 / 144
        return store(a + h, b + h) - store(a + h, b) - store(a, b + h) + store(a, b)

    for store in [
        lambda x, y: 2 * (sqrt(x) - sqrt(y)) ** 2,
        lambda x, y: (x - y) * log(x / y) / 2,
    ]:
        assert mixed(store, 1) < mixed(store, 2) < 0
    assert mixed(lambda x, y: (x - y) ** 2 / 2, 1) == pytest.approx(-1 / 144**2)
    assert mixed(lambda x, y: (x - y) ** 2 / 2, 2) == pytest.approx(-1 / 144**2)

    # An independent enumeration on a triangle. Step t has probability
    # 2^(-t). Surviving steps alternate between the two nonsink holders.
    peers = [[1, 2], [0, 2], [0, 1]]
    theory = account.ideal(peers, 0, 2)
    assert theory == {"mean_steps": "2", "variance": "20/9"}
    scores = [
        account.endpoint(peers, [(t + 1) // 2, t // 2, 0]) - t for t in range(1, 141)
    ]
    moment = sum(Fraction(z * z, 2**t) for t, z in enumerate(scores, 1))
    assert 0 < Fraction(20, 9) - moment < Fraction(1, 10**30)

    ranks = [1, 3, 0]
    current = 0

    def value(k, i):
        return account.endpoint(peers, k) - sum(k) + 2 * k[i]

    before = value(ranks, current)
    ranks[current] += 1
    after = [value(ranks, j) for j in peers[current]]
    assert sum(after) == 2 * before and max(after) > before > min(after)
    # A biased choice of recipient would spoil the conditional equality.
    assert 3 * after[0] + after[1] != 4 * before


def test_equal_length_alternatives():
    adjacent = list(map(set, candidate.contacts(federation(0))))
    live = set(range(len(adjacent))) - {10}
    for i, z in [(31, 44), (6, 30)]:
        triples = list(account.hubs(adjacent, live, 6, i, z))
        assert triples
        for j, u, v in triples:
            assert len({i, z, j, u, v}) == 5
            assert {i, z, u, v} <= adjacent[j] & live
            assert j in live
            assert {(a, b) for a in (i, u) for b in (z, v) if a in adjacent[b]} == {
                (i, z)
            }
            if i == 6:
                assert j in adjacent[6]
            else:
                assert j in account.reachable(adjacent, live - {i, z}, 6)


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
