"""Checks of the Hush coins on single modes in Fock space and on a settled Level-2 sphere.

    python -m pytest -q model/candidate_laws/hush/test_hush.py
"""

import numpy as np
import pytest
from scipy.linalg import expm

NF = 70  # Fock cutoff


def _ops():
    a = np.diag(np.sqrt(np.arange(1, NF)), 1).astype(complex)
    x = (a + a.conj().T) / np.sqrt(2)
    p = 1j * (a.conj().T - a) / np.sqrt(2)
    return a, x, p


def _gauss_state(nbar=0.3, r=0.25):
    """Zero-mean squeezed thermal state."""
    a, x, p = _ops()
    n = np.arange(NF)
    th = np.diag((nbar / (1 + nbar)) ** n / (1 + nbar)).astype(complex)
    Sq = expm(0.5 * r * (a @ a - a.conj().T @ a.conj().T))
    return Sq @ th @ Sq.conj().T


def _kraus(ell, basis):
    """Coin coupled by exp(-i ell p sigma_z / 2) from |+>, read in sigma_y or sigma_z."""
    _, _, p = _ops()
    Um, Up = expm(-0.5j * ell * p), expm(0.5j * ell * p)  # coin |0>, |1>
    if basis == "y":  # <y_o| = (<0| - i o <1|)/sqrt 2
        return {o: (Um - 1j * o * Up) / 2 for o in (1, -1)}
    return {1: Um / np.sqrt(2), -1: Up / np.sqrt(2)}


def _pair(rho, ell, t, w, first, pre_kick=0.0):
    a, x, p = _ops()
    Ut = expm(-1j * w * t * (a.conj().T @ a))
    if pre_kick:
        Dp, Dm = expm(-1j * pre_kick * p), expm(1j * pre_kick * p)
        rho = 0.5 * (Dp @ rho @ Dp.conj().T + Dm @ rho @ Dm.conj().T)
    K1, K2 = _kraus(ell, first), _kraus(ell, "y")
    tot = 0.0
    for o1, k1 in K1.items():
        r1 = Ut @ k1 @ rho @ k1.conj().T @ Ut.conj().T
        for o2, k2 in K2.items():
            tot += o1 * o2 * np.trace(k2 @ r1 @ k2.conj().T).real
    return tot


def _moments(rho, w, t):
    a, x, p = _ops()
    pt = p * np.cos(w * t) - x * np.sin(w * t)  # Heisenberg p(t) for H = w (x^2 + p^2)/2
    V0 = np.trace(rho @ p @ p).real
    Vt = np.trace(rho @ pt @ pt).real  # the squeezed state is not stationary
    W = np.trace(rho @ pt @ p)
    return V0, Vt, W.real, W.imag


@pytest.mark.parametrize("t", [0.4, 1.3, 2.9])
def test_field_coin_pairs_read_the_symmetric_function(t):
    rho, ell, w = _gauss_state(), 0.6, 0.7
    V0, Vt, S, _ = _moments(rho, w, t)
    exact = _pair(rho, ell, t, w, "y")
    assert abs(exact - np.exp(-(ell**2) * (V0 + Vt) / 2) * np.sinh(ell**2 * S)) < 1e-9


@pytest.mark.parametrize("t", [0.4, 1.3, 2.9])
def test_kick_coin_pairs_read_the_commutator(t):
    rho, ell, w = _gauss_state(), 0.6, 0.7
    _, Vt, _, Dm = _moments(rho, w, t)
    exact = _pair(rho, ell, t, w, "z")
    assert abs(exact - np.exp(-(ell**2) * Vt / 2) * np.sin(ell**2 * Dm)) < 1e-9


def test_coins_are_fair():
    rho, ell = _gauss_state(), 0.6
    for basis in ("y", "z"):
        for o, k in _kraus(ell, basis).items():
            assert abs(np.trace(k @ rho @ k.conj().T).real - 0.5) < 1e-10
    _, x, p = _ops()
    D = expm(-1j * 0.8 * p)  # a displaced state: kick coins stay fair, field coins lean
    rd = D @ rho @ D.conj().T
    for o, k in _kraus(ell, "z").items():
        assert abs(np.trace(k @ rd @ k.conj().T).real - 0.5) < 1e-10


@pytest.mark.parametrize("t", [0.9, 2.2])
def test_binary_kick_gives_cosines_and_the_bound_holds(t):
    """An earlier binary kick of x by +-delta multiplies the pair average by cos(a) with
    a = ell delta sin(w t); the Gaussian of equal variance gives exp(-a^2/2)."""
    rho, ell, w, delta = _gauss_state(), 0.6, 0.7, 0.5
    V0, Vt, S, _ = _moments(rho, w, t)
    exact = _pair(rho, ell, t, w, "y", pre_kick=delta)
    a = ell * delta * np.sin(w * t)
    base = np.exp(-(ell**2) * (V0 + Vt) / 2) * np.sinh(ell**2 * S)
    assert abs(exact - base * np.cos(a)) < 1e-9
    gauss = base * np.exp(-(a**2) / 2)
    err = abs(np.log(np.cos(a)) + a**2 / 2)
    assert err <= 1.01 * a**4 / 12 / (1 - 0.41 * a**2) + 1e-15
    assert abs(exact - gauss) <= abs(base) * (np.exp(err) - 1) + 1e-12


@pytest.fixture(scope="module")
def settled2():
    from .law import settle_sphere

    return settle_sphere(2, 1802)


def test_settled_sphere_coin_occupation_is_uniform(settled2):
    from . import coins, memory
    from .sphere import H

    s = settled2
    U = coins.coin_unit(s)
    g = 2e-3
    n1, _ = memory.occupation(s.w, coins.coin_fixed_point(s, g, U))
    n0, _ = memory.occupation(s.w, coins.coin_fixed_point(s, 0.0, U))
    ratio = (n1 - n0) / g**2
    assert np.all(np.abs(ratio / (1e4 / (8 * H)) - 1) < 0.05)
    assert n0.max() < 2e-3


def test_gaussian_bound_is_negligible(settled2):
    from . import campaign as K
    from . import coins

    s = settled2
    U = coins.coin_unit(s)
    P = K.Patch(s, 0)
    A, E = P.S.area[P.corners], P.e[P.corners]
    g = 1.633e-3
    bound, k, a = coins.gaussian_error_bound(s, g, U, E, A)
    assert bound < 1e-10 and k < 1e-6


def test_resting_cell_meets_the_four_carrier_conditions():
    from .carrier import check

    r = check()
    assert r["charges_match"] and r["faithful_rank"] == 12 and r["closed_dimension"] == 12
    assert r["reversible"] < 1e-12 and r["turns"] == 60 and r["turn_error"] < 1e-12
    assert r["equal_push"] == [4.0, 4.0, 4.0, -6.0, -6.0]
    assert r["records_separate_ports"]["mixed single"][0] == 11
