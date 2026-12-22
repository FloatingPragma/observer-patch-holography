"""Check the deadline and forecast without solving the renewal equations."""

import numpy as np
import pytest

from .. import echo, flight
from ..echo_clocks import FACE, HOLDER
from . import delay, score


def test_deadline_is_on_the_callers_clock():
    call, receive = (0, -1, 100), (0, 1, 200)
    tick, other = (1, 0, 0), (0, 0, 0)
    assert list(score.decode([call] + [other] * 90 + [tick] * 23 + [receive])) == [
        (100, 0)
    ]
    assert list(score.decode([call] + [tick] * 24 + [receive])) == [(100, 1)]
    assert list(score.decode([call] + [tick] * 24)) == [(100, 1)]
    assert list(score.decode([call] + [tick] * 23)) == []
    with pytest.raises(ValueError):
        delay.first_return([[1], [0]], 0, 0)


def by_hops(links, home, deadline):
    """First exit after k hops, multiplied by each k-hop waiting distribution."""

    def geom(r):
        return (r / (1 + r)) ** np.arange(deadline) / (1 + r)

    free, paid = geom(FACE), geom(FACE)
    for _ in range(delay.LOCK):
        paid = np.convolve(paid, geom(FACE / HOLDER))[:deadline]
    distribution = np.stack([free, paid])
    average = (free + paid) / 2
    leave = np.array(
        [int(home in neighbours) / len(neighbours) for neighbours in links]
    )
    leave[home] = 0
    sums = np.zeros((len(links), 2))
    bound = free
    for _ in range(64):
        sums += np.outer(leave, distribution.sum(axis=1))
        leave = np.array([np.mean(leave[list(neighbours)]) for neighbours in links])
        leave[home] = 0
        distribution = np.stack(
            [np.convolve(x, average)[:deadline] for x in distribution]
        )
        bound = np.convolve(bound, free)[:deadline]
    # Even if the remaining hitting probability is one and no holder
    # ever waits, the first 65 free dwells already cost too much.
    assert bound.sum() < 1e-14
    return sums


def test_prediction_without_clock_fit():
    links = [set() for _ in range(20)]
    for a, b in flight.layout()[0].pair:
        links[a].add(int(b))
        links[b].add(int(a))
    for home in range(20):
        expected = by_hops(links, home, delay.DEADLINE)
        result = delay.first_return(links, home)
        assert set(result) == links[home]
        for neighbour, rates in result.items():
            np.testing.assert_allclose(rates, expected[neighbour], rtol=1e-12)
            np.testing.assert_allclose(
                rates, [0.281120550453784, 0.01134854578017], atol=1e-13, rtol=0
            )


def test_intervention_replay_and_decoding(tmp_path):
    (tmp_path / delay.NAME).mkdir()
    r = delay.release((tmp_path, 261007001))
    assert score.verify(tmp_path, r) == r["contacts"]
    rows = echo.packet(tmp_path, r)
    _, links = echo.observed(rows)
    forecasts = {
        str(h): {str(k): v for k, v in delay.first_return(links, h).items()}
        for h in range(20)
    }
    counts, trips = score.score(rows, r["origin"], r["seed"], forecasts)
    assert counts["n0"] + counts["n1"] == delay.REQUESTS
    assert all(t["passive"] >= t["residual"] for t in trips)
    assert any(t["fixed"] for t in trips)
