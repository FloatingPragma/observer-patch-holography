"""Compare the reduced detector with individual words, including both charge signs."""

from math import pi

import numpy as np
import pytest
from scipy.optimize import brentq

from ...dynamics import Sector
from . import contact, meter, path


def bank(**settings):
    return {t: [contact.reports(0, t, n, **settings) for n in (0, 1)] for t in meter.STOPS}


def test_boundary_and_conjugation():
    assert np.array_equal(contact.Q, [path.charge(i) for i in contact.BASIS])
    for j in contact.BASIS[1:]:
        assert path.charge(j) == -path.charge(-j)
    words, h = path.release((1, -2), (0, 1, 2), live=True)
    assert h.shape == (1551, 1551) and not (h - h.T).nnz
    for word in words:
        leaf, spine = path.fluxes(word, (1, -2))
        left, right = (0,) + spine, spine + (0,)
        for i, (a, b) in enumerate(word):
            assert path.charge(b) + leaf[i] == 0
            assert path.charge(a) - leaf[i] + left[i] - right[i] == (-1, 3, -2)[i]
    inv, reverse = path.release((-1, 2), (0, 1, 2), live=True)
    rank = {word: i for i, word in enumerate(inv)}
    order = [rank[tuple((-a, -b) for a, b in word)] for word in words]
    assert not (h - reverse[order][:, order]).nnz


@pytest.mark.parametrize("sides", (0, 1, 2))
def test_all_binary_records(sides):
    for field in (-2, 0, 3):
        _, h = path.release((field,), range(sides))
        for t in meter.STOPS:
            v = path.pulse(h, t)
            assert abs(np.linalg.norm(v) - 1) < 1e-12
            for label in (-5, 5, 4):
                reduced = contact.reports(field, t, sides, label)
                raw = path.detect(v, label)
                np.testing.assert_allclose(raw, reduced, atol=1e-11, rtol=0)


def test_ground_line_from_a_different_equation():
    # Eliminate every occupied pair from the lowest eigenvector.
    def secular(x):
        return x - (pi/4)**2 * (.2/x + .6/(x+1/108) + .2/(x+9/108))

    expected = brentq(secular, .01, 1.)
    for label in (-5, 5, 4):
        (lo, hi), energies, weights = meter.read(bank(label=label))
        assert .77492019 < lo < expected < hi < .77492030
        assert min(weights) > 3e-5
        assert abs(weights @ energies) < 1e-12
        assert abs(weights @ (energies**2) - (pi/4)**2) < 1e-12
    (lo, hi), _, _ = meter.read(bank(gain=pi/8))
    assert .3827698 < lo < .38277008 < hi < .3827703


def test_reversed_field_and_unpriced_controller():
    # Swap the central fields of the two arms. This needs no quadratic price.
    for field in (-2, 0, 3):
        for price in (contact.price, lambda f: (f**2 + f**4/5)/108):
            for drift in (0., .013):
                z = meter.fringe(contact.reports(field, 3, 0, -5, electric=price, drift=drift))
                w = meter.fringe(contact.reports(field+3, 3, 0, 5, electric=price, drift=drift))
                assert abs(z*w - np.exp(-6j*drift)) < 1e-12
    # Matched controller work is invisible to the quotient.
    shifted = meter.read(bank(drift=.013))[0]
    assert shifted[0] < .77492024 < shifted[1]


def test_two_station_prediction():
    _, freq, weights = meter.read(bank())
    _, h = path.release((0,), (0, 1))
    for t in (2, 8, 19, 51, 102):
        assert t not in meter.STOPS
        predicted = meter.predict(contact.reports(0, t, 0), t, freq, weights, 2)
        direct = meter.fringe(path.detect(path.pulse(h, t)))
        assert abs(predicted - direct) < 1e-10
    other = meter.fringe(contact.reports(0, 8, 2, gain=pi/8))
    assert abs(other - meter.predict(contact.reports(0, 8, 0), 8, freq, weights, 2)) > .02


@pytest.mark.parametrize("gain", (pi/4, pi/8, 0.))
def test_vacancy_transport_and_all_empty_fringe(gain):
    # A,B,C are adjacent roots. The reference charge at A is parked.
    words, h = path.release((0, -1), (0, 1, 2), live=True, gain=gain)
    at_c = [word[2] == (5, 0) for word in words]
    bare = Sector([(1, 2)], {1: 5, 2: 0}, [-1])
    if gain:
        _, freq, weights = meter.read(bank(gain=gain))
    for t in (1, 2, 8, 19, 51, 102):
        full = path.pulse(h, t)
        # One of the ten source terms has a negative lower at B.
        stay, moved = bare.evolve(t)
        hit = np.linalg.norm(full[at_c])**2
        assert abs(hit - abs(moved)**2/20) < 1e-11
        if t == 2:
            assert .04998436 < hit < .04998437
        moment = weights @ np.exp(1j*t*freq) if gain else 1.
        idle = meter.fringe(contact.reports(0, t, 0))
        expected = idle * abs(moment)**2 * moment**2 * stay * np.exp(1j*t/108)
        assert abs(expected - meter.fringe(path.detect(full))) < 1e-10


def test_failure_controls():
    with pytest.raises(ValueError, match="interference"):
        meter.read(bank(copied=True))
    with pytest.raises(ValueError, match="unresolved"):
        meter.read(bank(gain=0.))
    with pytest.raises(ValueError, match="unresolved"):
        meter.read(bank(), error=1e-6)
    with pytest.raises(ValueError, match="probabilities"):
        meter.fringe(np.full((2, 4), np.nan))
    with pytest.raises(ValueError, match="one or two"):
        contact.terminal(0, -1, 2)
    with pytest.raises(ValueError, match="once"):
        path.release((0,), (0, 0))
