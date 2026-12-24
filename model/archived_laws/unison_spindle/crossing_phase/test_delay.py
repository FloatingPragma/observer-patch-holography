"""Check continuous coverage and the cost of allowing exceptions."""

import numpy as np
import pytest

from .. import clock, charged_flight
from . import pairs, records, delay


def test_envelope():
    theta, cuts = delay.vertices()
    np.testing.assert_allclose(theta[:, :4].sum(axis=1), clock.LOW)
    for k, i in zip(delay.LOWER, cuts, strict=True):
        link = theta[:, 1:3].sum(axis=1)
        assert np.all(link[:i] < k * clock.LOW / delay.N - 1e-10)
        assert np.all(link[i:] >= k * clock.LOW / delay.N - 1e-10)
    r = records.route(*charged_flight.delivery("L1-6092"))
    terms = records.spectrum(r[0], *r[3:])
    lo, hi = delay.envelopes(terms, 1e-7)
    assert (np.diff(lo, axis=1) >= 0).all() and (np.diff(hi, axis=1) <= 0).all()
    # Independent random interior splits and exact threshold faces.
    rng = np.random.default_rng(202)
    for j, k in enumerate(delay.LOWER):
        b = rng.uniform(k / delay.N, 1, 100)
        b[::2] = k / delay.N
        x, y = rng.random((2, len(b)))
        t = np.column_stack(
            [
                (1 - b) * x,
                b * y,
                b * (1 - y),
                (1 - b) * (1 - x),
                np.full(len(b), clock.RHO),
            ]
        )
        prob = abs(terms @ np.exp(-1j * clock.LOW * (pairs.CHARS.ix @ t.T))) ** 2
        assert np.all(prob >= lo[:, j, None])
        assert np.all(prob <= hi[:, j, None])


def test_exceptions():
    charges = np.array([3.0, 1.0, 7.0, 2.0])
    assert delay.required(-1, charges) == 0
    assert delay.required(8.5, charges) == pytest.approx(1.5)
    assert delay.required(12, charges) == pytest.approx(3.0)
    with pytest.raises(ArithmeticError):
        delay.required(15, charges)
    # Arbitrary mixtures, with half the trials weighted as exceptions.
    for p, r, s in ((0.1, 0.3, 0.06), (0.7, 0.5, 0.75)):
        q = np.clip(p, 0.3, 0.5)
        for t in (0.0, 0.03, 0.5, 1.0):
            truth = (1 - t) * r + t * s
            log_mean = np.log(truth * p / q + (1 - truth) * (1 - p) / (1 - q))
            price = max(0, (s - q) * (p - q) / (q * (1 - q)))
            assert log_mean <= t * price + 1.0e-14
