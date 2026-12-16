"""Check the charge clock against direct time evolution, off-scale prices and aliases."""

import numpy as np
import pytest
from scipy.linalg import expm

from .. import loop, transport
from . import cubic, pulse


def test_harmonic_mixture_and_tail():
    t = np.linspace(-1.2, 1.2, 1001)
    values = np.sin(np.outer(t, np.arange(1, cubic.STOP+1))) @ cubic.harmonics().T
    np.testing.assert_allclose(values, np.column_stack((t, t**3)), rtol=0, atol=1e-13)
    assert max(cubic.tail()) < 2.3e-13
    assert cubic.propagation_bound() < 4e-48


def test_all_counts_dense():
    p = loop.three()
    h = transport.hamiltonian(p.operator(), (-.06, .06)).toarray()
    series = cubic.histories(p, h, cubic.NEW)
    for count, reply in enumerate(series, 1):
        wanted = pulse.matrix(p, h, pulse.PITCH*cubic.NEW, lambda a, b: expm(-1j*count*a) @ b)
        np.testing.assert_allclose(reply, 1j*wanted, rtol=0, atol=1e-13)


def test_same_signal_distinct_prices():
    p = loop.three()
    q = p.operator()
    rng = np.random.default_rng(945)
    other = np.random.default_rng(300)
    blank = cubic.collect(p, q, (0., 0.), cubic.NEW, rng, other)
    for m in (.014, .075, -.11):
        charge = cubic.collect(p, q, (-m, m), cubic.NEW, rng, other)
        for key in ("short", "range"):
            lo, hi = cubic.infer(charge, blank, key)["gap"]
            assert lo < abs(m) < hi
    assert cubic.infer(blank, blank)["gap"] is None
    with pytest.raises(ValueError):
        cubic.collect(p, q, (-.01, .07), cubic.NEW, rng, other)


def test_alias_and_missing_signal():
    rng = np.random.default_rng(2)
    with pytest.raises(ValueError, match="alias"):
        cubic.extend(np.array([.01, .02]), .015, 41, rng)
    with pytest.raises(ValueError, match="current"):
        cubic.response({k: dict(range=(0., .1)) for k in ("one", "plus", "minus")}, "range")


def test_reference_drift_on_odd_powers():
    # If some paths alone pay the offset, h+u changes the cubic transfer,
    # even with the same positions and spin part. All paths must match waits.
    q = loop.three().operator()
    n = q.shape[0]
    h = transport.hamiltonian(q, (-.02, .02)).toarray()
    u = .07
    shifted = h+u*np.eye(2*n)
    excess = np.linalg.matrix_power(shifted, 3)-np.linalg.matrix_power(h, 3)
    np.testing.assert_allclose(excess[:n, n:], 3*u*u*h[:n, n:], rtol=0, atol=1e-14)
