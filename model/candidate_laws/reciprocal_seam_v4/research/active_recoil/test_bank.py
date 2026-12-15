"""Check all donor columns, the stable reference and the active work calibration."""

import numpy as np
import pytest
from scipy.linalg import block_diag, expm

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..port_crossings import occupied
from ..port_motion import ports
from . import bank, compensation, meters, reader, replay


@pytest.mark.parametrize("side", [0, 1])
def test_exact_transfer_and_fixed_filling_increment(side):
    h = occupied.guide(side)
    m = h[:24, :24]
    identity = np.eye(72)
    uniform = bank.A
    assert np.linalg.norm(h @ uniform-uniform @ m) < 1e-12
    e, v = np.linalg.eigh(h)
    assert np.sum(e < 0) == 24
    assert np.max(abs(e[24:26]-np.linalg.eigvalsh(m)[0])) < 1e-11
    assert e[26]-e[25] > .3
    for target in (h, replay.detune(h)):
        u, w = bank.couple(target)
        assert np.linalg.norm(u @ bank.D+1j*np.vstack((np.zeros((24, 24)),
                                                    uniform @ expm(-2j*m)))) < 1e-11
        free = block_diag(m, target)
        assert np.linalg.norm(free @ w-w @ free) < 1e-11
        # The full space orthogonal to the admission is left on its ordinary motion.
        complement = np.vstack((np.zeros((24, 72)), identity-uniform @ uniform.T))
        assert np.linalg.norm((u-expm(-2j*free)) @ complement) < 1e-11
    # Compare one-body reference error with the full determinant overlap.
    x, book = bank.background(h, 128)
    leak = book["leak"]
    assert .01 < leak < .02
    lost = 1-abs(np.linalg.det(v[:, :24].conj().T @ x))**2
    assert .99*leak**2 < lost < leak**2+1e-11


@pytest.mark.parametrize("side", [0, 1])
def test_meter_as_an_operator(side):
    p = meters.instruments(ports.links(3 if side else -3))
    assert p.shape == (10, 72, 72)
    # Each selector samples one of twelve contact pairs or one of 24 bridge pairs.
    assert np.min(np.linalg.eigvalsh(p)) > -1e-12
    assert np.max(abs(np.trace(p, axis1=1, axis2=2)-1)) < 1e-12
    w = meters.weights(RATE, 1/PHASE_DENOMINATOR)
    h = occupied.guide(side)
    assert np.linalg.norm(np.einsum("i,ijk->jk", w, p)-h) < 1e-12
    # Dividing the three pair measurements by the seat count loses half their weight.
    w[[0, 4, 8]] /= 2
    assert np.linalg.norm(np.einsum("i,ijk->jk", w, p)-h) > 3


def test_energy_offset_escapes_the_entire_motion_record():
    h = occupied.guide(0)
    changed = h+.2*np.eye(72)
    x = bank.A[:, :2].copy()
    x[48:] *= -1
    for t in (0, 1, 5, 37):
        a = expm((-1j*t)*h) @ x
        b = expm((-1j*t)*changed) @ x
        assert np.linalg.norm(a @ a.conj().T-b @ b.conj().T) < 1e-11
    assert np.max(abs(np.linalg.eigvalsh(changed)-np.linalg.eigvalsh(h)-.2)) < 1e-12


@pytest.mark.parametrize("side", [0, 1])
@pytest.mark.parametrize("rails", [0, 1, 2])
def test_long_exposures_from_an_independent_contact_column(side, rails):
    """Audit the numerical allowance using the analytical lower line only in this test."""
    h = compensation.supplied(occupied.guide(side, settings=(0, 0, 0)), rails)
    m = np.linalg.eigvalsh(h[:24, :24])[0]
    c = np.sqrt((1+1/np.sqrt(5))/2)
    d = (1-rails)*9/PHASE_DENOMINATOR
    predicted = RATE+d/2-np.hypot(RATE*c, d/2)
    assert abs(m-predicted) < 1e-12
    x = bank.A @ np.linalg.eigh(h[:24, :24])[1][:, :2]
    times = np.r_[reader.TIMES, 2*np.array(reader.TIMES), reader.STOPS]
    for s in (*reader.TRAIN, *reader.AUDIT, reader.RESERVE):
        e, v = np.linalg.eigh(bank.bridge(h, s))
        energy = np.hypot(predicted, np.sqrt(2)*s*RATE)
        opp = x.copy()
        opp[48:] *= -1
        initial = v.conj().T @ opp
        take = bank.B.T @ v
        for t in times:
            p = take @ (np.exp(-1j*e*t)[:, None]*initial)
            rate = 2*(s*RATE*np.sin(t*energy)/energy)**2
            assert np.linalg.norm(p.conj().T @ p-rate*np.eye(2)) < 1e-6
