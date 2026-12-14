"""Test the split meter before reduction and the phase of a filled launch."""

from fractions import Fraction
from itertools import permutations
from math import factorial, sqrt

import numpy as np
import pytest
from scipy.linalg import expm

from . import compare, meter
from .arms import Arms
from .channels import Tracks
from .independent import filter_tracks, launch, orders, parallel, path, simultaneous
from .separation import attempt, certificate, contact, receipt


def test_transfer_enclosure():
    # 3.1415926 < pi < 3.1415927. Alternating Taylor sums enclose sin(w)/w.
    lo, hi = [(Fraction(j, 10**7)/4)**2 for j in (31415926, 31415927)]

    def sinc(g2, last):
        w2 = g2 + Fraction(1, 72**2)
        return sum((-w2)**k/factorial(2*k+1) for k in range(last+1))

    lower, upper = lo*sinc(hi, 7)**2, hi*sinc(lo, 8)**2
    assert (1-2*lower)*10**6 < 68 and 2*upper < 1
    for field in (-2, -1):
        assert float(lower) < abs(contact(field)[1, 0])**2 < float(upper)
    assert certificate() == Fraction(427758817631, 6291456000000)
    assert sqrt(120)*float(certificate())**12 < 1.1e-13


def parity(w):
    return (-1)**sum(x > y for i, x in enumerate(w) for y in w[i+1:])


@pytest.mark.parametrize("first,passes", ((0, 1), (1, 8), (0, 96), (1, 96)))
def test_branch_weights_and_phases(first, passes):
    v, raw = filter_tracks(first, passes)
    p = orders(v)
    q, fail, tests = attempt(first, passes)
    np.testing.assert_allclose(p*np.exp(-1j*np.angle(p[0])), q, atol=3e-14, rtol=0)
    np.testing.assert_allclose(raw, fail, atol=3e-15, rtol=0)
    success = np.vdot(v, v).real
    assert abs(success + raw.sum() - 1) < 1e-13
    assert abs(tests - np.arange(1, len(raw)+1) @ raw.sum(axis=1) - len(raw)*success) < 1e-11
    sign = np.array([parity(w) for w in permutations(range(5))])/sqrt(120)
    assert abs(abs(sign @ p) - 1/sqrt(120)) < 1e-14
    if passes == 96:
        assert np.linalg.norm(p/np.linalg.norm(p) - np.exp(1j*np.angle(p[0]))*sign) < 1.1e-13
        assert success == pytest.approx(1/120, abs=1e-14)
        rep = receipt(first)
        assert rep["mean_tests"] == pytest.approx(627.640829)
        assert rep["failure_after_551"] < .01 < (1-success)**550


def test_inactive_and_copied_controls():
    v, fail = filter_tracks(1, gain=0)
    assert abs(v[tuple(range(5))]) == pytest.approx(1.)
    assert not np.any(fail)
    p = abs(contact(-1)[1, 0])**2
    # Reading both tracks after each split leaves a classical order.
    pair = np.kron(contact(-1), contact(-1))
    survived = abs(pair[1:3, 1:3])**2
    copied = np.linalg.matrix_power(survived, 384)[:, 0].sum()
    assert abs(copied/((1-p)**2 + p**2)**384 - 1) < 2e-12
    assert 2e-116 < copied < 3e-116


def test_independent_lift_including_overlap_and_double_loads():
    s = path(1)
    h = simultaneous(s)
    r = Arms()
    tracks = Tracks()
    code = tracks.encode(r.lookup, True)

    def lift(x):
        out = np.zeros((10,)*5, complex)
        out[tuple(tracks.sites.T)] = code @ x
        return out

    rng = np.random.default_rng(16)
    v = rng.standard_normal(len(r.words)) + 1j*rng.standard_normal(len(r.words))
    v /= np.linalg.norm(v)
    full = lift(v)
    tangent = sum(np.moveaxis(np.tensordot(h, full, axes=(1, i)), 0, i) for i in range(5))
    assert np.linalg.norm(tangent-lift(r.h @ v)) < 2e-14
    prepared, _ = filter_tracks(1)
    initial = launch(prepared)*np.exp(-1j*np.angle(prepared[tuple(range(5))]))
    for t in (0, 1, 2, 57):
        out = parallel(expm(-1j*t*h), initial)
        assert np.linalg.norm(out-lift(r.wait(r.launch(), t))) < 5e-13
    rates = compare.moving(r)
    lo, hi = meter.infer(rates)["pair"]
    assert lo < 1/36 < hi
