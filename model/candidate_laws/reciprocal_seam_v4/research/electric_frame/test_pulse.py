"""Audit the work, preparation, independent clock and discarded paths of a neutral visit."""

from itertools import product
from math import asin, cos, pi, sin

import numpy as np
import pytest

from ...dynamics import RATE
from ..charged_words.words import N
from . import contact, impulse, pulse


def test_same_work_operator_with_different_returns():
    k = pulse.compression()
    np.testing.assert_allclose(RATE*(np.eye(N)-k), contact.price(), atol=1e-14)
    rng = np.random.default_rng(744)
    v = rng.normal(size=(2, 12, N))+1j*rng.normal(size=(2, 12, N))
    v /= np.linalg.norm(v)
    np.testing.assert_allclose(pulse.swap(pulse.swap(v)), v, atol=1e-14)
    expected = (1-1j)*v/2+(1+1j)*pulse.swap(v)/2
    np.testing.assert_allclose(pulse.visit(v, False), expected, atol=1e-14)
    np.testing.assert_allclose(pulse.visit(v), 2*pulse.same(expected)-expected, atol=1e-14)
    for x in (np.eye(N)[0], v[0, 0]/np.linalg.norm(v[0, 0])):
        z = pulse.start(x)
        change = pulse.visit(z)
        missing = np.linalg.norm(change-pulse.same(change))**2
        assert missing == pytest.approx((1-np.linalg.norm(k @ x)**2)/2)


def test_alternating_sign_filter_against_all_short_histories():
    values, u = np.linalg.eigh(pulse.compression())
    x = pulse.start(np.eye(N)[0])
    for n in (2, 4, 6):
        rates = dict(kept=0., other_return=0., away=0.)
        for signs in product((1, -1), repeat=n):
            v = x
            for i, s in enumerate(signs):
                if i % 2:
                    v = pulse.same(v) if s == 1 else v-pulse.same(v)
                else:
                    v = (v+s*pulse.swap(v))/2
            flips = sum(a != b for a, b in zip((1, *signs), signs))
            key = "away" if signs[-1] < 0 else "kept" if 4*flips <= n else "other_return"
            rates[key] += float(np.linalg.norm(v)**2)
        assert sum(rates.values()) == pytest.approx(1.)
        for key in rates:
            expected = sum(abs(a)**2*pulse.distribution(c, n)[key]
                           for a, c in zip(u[0], values, strict=True))
            assert abs(expected-rates[key]) < 1e-12
    with pytest.raises(ValueError):
        pulse.distribution(.5, 3)


def test_two_frequencies_and_the_work_of_enabling_each_switch():
    x, prep = pulse.prepare()
    assert prep["kept"] == pytest.approx(1/120)
    assert prep["contamination"] < 1e-22
    assert abs(np.vdot(impulse.cool()[0], x))**2 > 1-1e-12
    c = cos(pi/5)
    delta = pi/2-asin(sin(RATE)*c)
    r = pulse.sample()
    assert r["work"][0] < RATE*(1-c) < r["work"][1] < r["phase"][0]
    assert r["phase"][0] < delta-pi/4 < r["phase"][1]
    first = r["visits"][0]
    assert first["last_switches"] == pytest.approx([.5, (1-c)/2, .5, (1-c*c)/2])
    assert abs(r["first"]/r["trials"]-first["returned"]) < r["error"]
    assert abs(first["last_switches"][1]-r["visits"][1]["last_switches"][1]) > .05
    for row in r["visits"]+r["held"]:
        t = row["visits"]
        amplitude = (cos(t*delta)-1j*cos(RATE)*sin(t*delta)/sin(delta))*np.exp(1j*t*pi/4)
        assert abs(amplitude-(2*row["real"]-1+1j*(2*row["imag"]-1))) < 1e-10
        assert abs(row["returned"]-abs(amplitude)**2) < 1e-10
    for (lo, hi), row in zip(r["forecast"], r["held"], strict=True):
        assert lo < row["returned"] < hi
    assert r["idle"][-1]["returned"] == pytest.approx(1.)
    assert r["visits"][1]["returned"] < .9
    with pytest.raises(ValueError):
        pulse.infer([[.5, .5]]*len(pulse.COUNTS), .001)
    with pytest.raises(ValueError):
        pulse.forecast(7, (.7, .8), (-.1, .1))
