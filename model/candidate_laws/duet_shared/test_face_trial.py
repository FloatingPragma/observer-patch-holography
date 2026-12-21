"""Exercise matched launch, replay, off-face prediction and held diagnostics."""

from copy import deepcopy
from fractions import Fraction
import json

import numpy as np
import pytest
from sympy import Rational

from . import (
    echo,
    face_balance,
    face_clock,
    face_count,
    face_read as reader,
    face_replay,
    face_source,
    face_trial as trial,
    flight,
    outside,
)


def test_front_formula_over_the_whole_boundary():
    inv = outside.inverse()

    def response(group):
        indices = [
            outside.PAIRS.index(e) for e in outside.links() if group.issuperset(e)
        ]
        return sum((inv[i, :] for i in indices), inv[0, :] * 0)

    front = response(trial.FRONT)
    ring = response(trial.RING)
    assert list(front) == (
        [Rational(94794958, 123113787)]
        + [Rational(-2309, 6294)] * 5
        + [Rational(-641409, 4319782)] * 5
        + [Rational(-6736579, 6479673)] * 5
        + [0] * 4
        + [Rational(2647, 4118)] * 10
    )
    assert list(ring) == [0] * 20 + [1] * 10
    assert (response(trial.BACK) - Rational(2647, 4118) * ring)[:, 16:].is_zero_matrix
    assert reader.RATIO == float(Fraction(2647, 4118))
    assert reader.DIAGONAL == pytest.approx(float(Fraction(3 * 724, 19 * 2059)))


@pytest.mark.parametrize("name", flight.LAWS)
def test_equal_means_do_not_force_equal_regions(name):
    cap, classes = trial.schedule(name)
    assert all(len(s) == 10 for s in classes.values())
    result = face_balance.response(name, cap)
    assert 0.098 < result["front"] < 0.103
    assert 0.008 < result["diagonal"] < 0.009
    assert result["ring"] * reader.DIAGONAL == pytest.approx(result["diagonal"])
    assert result["marginal_bound"] < 1e-10
    with pytest.raises(AssertionError):
        face_balance.response(name, 0.5)


@pytest.mark.parametrize("name", flight.LAWS)
def test_actual_strict_split_and_free_history(tmp_path, name):
    folder = tmp_path / "ring"
    (folder / name).mkdir(parents=True)
    r = json.loads(flight.encode(trial.release((folder, (name, "belts", 261051000)))))
    caps = {name: trial.schedule(name)[0]}
    n, attempts = face_replay.verify(folder, caps, r)
    assert n == r["contacts"] and attempts >= 1
    bad = deepcopy(r)
    bad["preparation"]["flip"] ^= 1
    with pytest.raises(AssertionError):
        face_replay.verify(folder, caps, bad)
    rows = echo.packet(folder, r)
    # Omit every off-ring question and reverse the remaining presentation.
    observed = reader.ring_read(reader.deliver(rows, trial.RING))
    redacted = [row for row in rows[::-1] if set(row[3]) <= trial.RING]
    assert observed == reader.ring_read(reader.deliver(redacted, trial.RING))


def test_short_and_repeated_pages():
    assert not reader.deliver([], trial.FRONT)
    sample = reader.face_read(set(), trial.FRONT)
    assert not any(sample.values())
    tick = [
        "face",
        0,
        1,
        [10, 11, 12, 13, 14],
        [1, 1, 1, 0, 0],
        None,
        [7, 6, 7, 6, 6],
        [7, 6, 7, 6, 6],
        None,
    ]
    edge = deepcopy(tick)
    edge[6] = edge[7] = [7, 6, 6, 6, 7]
    repeated = reader.deliver([tick, tick, edge], trial.FRONT)
    assert reader.face_read(repeated, trial.FRONT) == dict(
        closed=0, inside=2, views=3, filled=0, ready=0
    )
    product = face_source.instruments(repeated)
    # Three ready bits form one diagonal and four ready/wait diagonals.
    low = 1 - 1 / outside.P
    assert product["products"] == pytest.approx(3 * (low**2 + 4 * low))
    assert product["views"] == 3
    with pytest.raises(ValueError):
        reader.estimate([sample, sample], "inside", "views")


def test_clock_likelihood_and_interval_controls():
    row = dict(occupied=0, both=0, empty=0, blank=0, score=0.0)
    assert reader.wait_test([row, row])["decision"] == "unresolved"
    assert reader.wait_test([row, dict(row, occupied=500)])["decision"] == "duet"
    assert (
        reader.wait_test([row, dict(row, occupied=500, both=16)])["decision"]
        == "duet_shared"
    )
    assert face_source.bounds(0, 512, False)["entropy_lower"] is None
    for shared in (False, True):
        limits = face_source.bounds(0.15, 512, shared)
        assert 0.05 < limits["ring"][0] < 0.06
        assert limits["entropy_lower"] > 0
        assert np.allclose(limits["front"], reader.RATIO * np.array(limits["ring"]))
        assert np.allclose(limits["inside"], reader.DIAGONAL * np.array(limits["ring"]))


@pytest.mark.parametrize("name", flight.LAWS)
def test_opposite_clock_contrasts_at_matched_mean(name):
    a, k, _, words = face_clock.instrument(name)
    home = words[[i for i in range(32) if i & 8]].sum(axis=0)
    rates = face_count.enclose(name, trial.schedule(name)[0])
    for n, limits in rates.items():
        reached = a @ np.linalg.matrix_power(k, int(n))
        ticks = reached @ home / reached.sum(axis=1)
        for observed, (low, high) in zip(ticks, limits, strict=True):
            assert low <= observed <= high
    assert rates["1"][0][1] + 0.00011 < rates["1"][1][0]
    assert rates["20"][1][1] + 0.000035 < rates["20"][0][0]
