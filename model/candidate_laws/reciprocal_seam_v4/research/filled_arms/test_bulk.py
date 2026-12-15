"""Falsify the clock from actual loads, directed work and a different preparation."""

from math import asin, cos, hypot, pi, sin, sqrt

import numpy as np
import pytest

from ...dynamics import RATE
from . import bulk, screen
from .independent import filter_tracks, histogram, launch, parallel, path


def bracket(rates):
    return [(x-1e-10, x+1e-10) for x in rates[:4]]


@pytest.mark.parametrize("first", (0, 1))
def test_two_fits_and_the_withheld_stationary_response(first):
    s = path(first)
    assert s.layers == ((0, 1, 2, 3, 4), (5, 6, 7, 8))
    fit = bulk.infer(bulk.rates(s))
    rates = screen.readings(s)
    short = screen.direct(bracket(rates))
    sampled = screen.sample(rates)
    delta = (2*first-1)/72
    w = hypot(delta, RATE)
    b = delta*sin(w)/w
    phase = 2*asin(abs(b))
    for result in (fit, short, sampled["prediction"]):
        assert result["direction"] == 2*first-1
        assert .023 < result["pair"][0] < phase < result["pair"][1] < .027
    for lo, hi in (short["rest"], sampled["prediction"]["rest"], sampled["observed"]):
        assert lo < rates[4] < hi
    full, spare = bulk.arrive(s, pi)
    for (lo, hi), value in zip(fit["rest"], 5*(full-spare), strict=True):
        assert lo < value < hi
    assert abs(5*(full-spare)[0] - 2*rates[4]) < 1e-14
    bills = bulk.work(s, fit)
    expected = 2*delta*cos(w)/sqrt(1-b*b)
    promoted = bills[0]-bills[1]
    np.testing.assert_allclose(promoted[:2], [[expected, 0]]*2, atol=3e-14, rtol=0)
    assert abs(promoted[2, 0] - expected) < 3e-14
    assert .00392 < abs(promoted[2, 1]) < .00394
    assert .01964 < abs(expected) < .01965
    assert phase-abs(expected) > .005


def test_phases_are_stationary_only_inside_the_comparison():
    s = path(1)
    fit = bulk.infer(bulk.rates(s))
    for sign, vector in zip((1, -1), bulk.rest_vectors(fit), strict=True):
        v = bulk.packet(pi, vector)
        out = s.evolve(2, v)
        ratio = out[1:-1]/v[1:-1]
        np.testing.assert_allclose(ratio, ratio[0], atol=2e-14, rtol=0)
        assert np.min(abs(out[[0, -1]] - ratio[0]*v[[0, -1]])) > .1
        if sign == 1:
            upper = ratio[0]
        else:
            assert fit["pair"][0] < np.angle(ratio[0]/upper)/2 < fit["pair"][1]


def test_five_independent_tracks_retain_every_load():
    s = path(1)
    v, _ = filter_tracks(1)
    state = launch(v)
    u = {t: np.stack([s.evolve(t, v) for v in np.eye(10)]).T for t in (1, 2, 4)}

    def compare(unitary, expected):
        p = histogram(parallel(unitary, state), 4)
        assert abs(sum(p)-1) < 3e-13
        assert abs(p[1]-expected) < 2e-13 and sum(p[2:]) < 1e-25

    for k, expected in zip(screen.SETTINGS, screen.readings(s), strict=True):
        compare(u[1 if k is None else 2] @ screen.probe(k), expected)
    for k in (*bulk.PITCHES, pi):
        direct, spare = bulk.arrive(s, k)
        for t, p, q in zip((2, 4), direct, spare, strict=True):
            compare(u[t], p)
            compare(u[t] @ bulk.move_to_spare(k), q)

    hist = screen.bunch(1)
    assert hist["labelled"][2] == pytest.approx(.0625)
    assert hist["filtered"][2] < 1e-25
    assert abs(np.arange(6) @ np.subtract(hist["filtered"], hist["labelled"])) < 2e-13


@pytest.mark.parametrize("change", ("off", "field", "tilt", "priority"))
def test_changed_laws_and_changed_schedule(change):
    s = path(1)
    if change == "off":
        s.swaps[:] = np.arange(10)
    elif change == "field":
        s.electric[:] = 0
    elif change == "tilt":
        s.electric += np.arange(10)/108
    else:
        s.layers = s.layers[::-1]
    with pytest.raises(ValueError):
        bulk.infer(bulk.rates(s))
    with pytest.raises(ValueError):
        screen.direct(bracket(screen.readings(s)))


def test_too_few_counts_or_inconsistent_strength():
    s = path(1)
    rates = screen.readings(s)
    with pytest.raises(ValueError):
        screen.sample(rates, trials=100)
    rates[1] *= .8
    with pytest.raises(ValueError, match="visibility"):
        screen.direct(bracket(rates))
    raw = bulk.rates(s)
    # Preserve both frequency ratios but cut one strength in half.
    raw[0, 1] = raw[0].mean(axis=0)
    with pytest.raises(ValueError, match="orientation"):
        bulk.infer(raw)
