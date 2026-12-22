"""Solve a different boundary problem to check the round-trip clock law."""

from math import sqrt

import numpy as np
import pytest

from . import echo, echo_clocks, flight, opposite, ranging, range_test


def graph():
    links = [[] for _ in range(20)]
    for i, j in flight.layout()[0].pair:
        links[i].append(int(j))
        links[j].append(int(i))
    return links


def test_all_directed_pairs_by_stopped_rewards():
    links = graph()
    forecast = ranging.shells(links)
    transition = np.zeros((20, 20))
    for i, row in enumerate(links):
        transition[i, row] = 1 / 3

    def before(boundary, reward):
        m = np.eye(20) - transition
        m[boundary, :] = np.eye(20)[boundary]
        values = np.array(reward, dtype=float)
        values[boundary] = 0
        return np.linalg.solve(m, values)

    for a in range(20):
        to_a = before(a, np.ones(20))
        for b in range(20):
            if a == b:
                continue
            j = forecast["shell"][a][b] - 1
            assert to_a[b] == pytest.approx((19, 27, 32, 34, 35)[j])
            hit = transition[a] @ before([a, b], transition[:, b]) + transition[a, b]
            assert forecast["hit"][j] == pytest.approx(hit)
            for clock, z in [
                ("paused", 0),
                ("continuous", echo_clocks.Q / echo_clocks.P),
            ]:
                # A starts after departure. Pay no reward there on the first step.
                reward = np.ones(20)
                reward[a] = z
                expected = echo_clocks.FACE * (
                    transition[a] @ before(b, reward) + to_a[b]
                )
                assert forecast[clock][j] == pytest.approx(expected)


def test_second_shell_is_the_midpoint_only_for_the_walk():
    forecast = ranging.shells(graph())
    x = np.array([forecast["paused"], forecast["continuous"]])
    for key in ("round", "centred"):
        assert np.all(range_test.paired(x, forecast[key]) > 0)
    np.testing.assert_allclose(
        range_test.paired(x, forecast["resistance"]), 0, atol=1e-10
    )
    np.testing.assert_allclose(2 * x[:, 1], x[:, 0] + x[:, -1], atol=1e-10, rtol=0)
    # s2^2 < s1*s5. The distance is strictly convex in log(s).
    assert 1 / 3 < sqrt((3 - sqrt(5)) / 6)


def test_via_excludes_only_origin_holds():
    # Synthetic delivery with three complete excursions. The last revisits
    # every target. It must not replace any earlier return.
    m = echo.Mark
    path = [0, 1, 2, 0, *range(1, 20), 0, *range(1, 20), 0]
    pairs = []
    for i, (a, b) in enumerate(zip(path, path[1:])):
        pairs.append(
            (m(a, 20 * i + 8, 0, 3 * i + 2), m(b, 20 * (i + 1), 0, 3 * (i + 1)))
        )
    result = range_test.via(pairs[::-1], 0)
    assert result[1] == result[2] == (7, 7)
    assert result[3] == result[19] == (65, 67)


def test_deleted_contact_rejected():
    links = graph()
    links[0].pop()
    with pytest.raises(AssertionError):
        ranging.shells(links)


def test_opposite_distribution_on_addresses_and_shells():
    links = graph()
    forecast = ranging.shells(links)
    m = opposite.geometric_means()
    assert m.sum() == pytest.approx(forecast["paused"][-1])
    assert len(m) == 9
    for a in (0, 13):
        b = forecast["shell"][a].index(5)
        p = opposite.away_lengths(links, a, b)
        assert p.sum() == pytest.approx(1)
        k = np.arange(len(p))
        assert (p @ k) == pytest.approx(66.5)
        f = echo_clocks.FACE
        var = f * (1 + f) * (p @ k) + f**2 * (p @ ((k - 66.5) ** 2))
        assert m @ (1 + m) == pytest.approx(var)
        for n, marks in ((1, 250), (2, 2000), (96, 69395)):
            by_visits = opposite.mixed_tail(p, n, marks)
            assert opposite.lower_tail(n, marks) == pytest.approx(by_visits, abs=1e-10)


def test_paused_clock_does_not_count_an_early_return_twice():
    def row(a, b):
        return (
            "reserve",
            5,
            0,
            (a, b),
            (True, True),
            None,
            (7, 6),
            (6, 7),
            "transferred",
        )

    face = ("face", 0, 1, (0,), (True,), None, (6,), (6,), "stable")
    rows = [
        face,
        row(0, 1),
        face,
        row(1, 0),
        face,
        row(0, 1),
        row(1, 2),
        face,
        row(2, 1),
        face,
        row(1, 0),
        face,
    ]
    assert opposite.scan(rows, 0, 2) == (3, 4)
    with pytest.raises(ValueError):
        opposite.scan(rows, 0, 3)
