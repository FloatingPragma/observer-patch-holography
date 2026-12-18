"""Check the detectors against independent many-body propagation in the Gauss basis."""

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from ....reciprocal_seam_v6.geometry import load_sphere
from ..law import hopping
from .__main__ import ERROR, TILT, TWIST
from .contact import panel, physical
from .echo import (RESIDUES, clock, decode, elapsed, instrument, second_moment, shift, signed,
                   tilt_band, transfer_band, twist_band)
from .law import ORDER, Gauge, prices
from .neutral import line


def opened():
    return panel(hopping(load_sphere(1)), [0, 16], 2)


def contains(band, value):
    assert band.low <= value <= band.high


@pytest.mark.parametrize("p", RESIDUES)
def test_all_residues_without_a_charged_reference(p):
    t = opened()
    meter = instrument(csr_matrix(t), 1, 18, 0, 1)
    mass = -12 if p < 0 else 8
    system = physical(t, 2, p, mass, Gauge())
    fresh = system.launch()
    counts = system.ports(fresh, TWIST)
    assert decode(counts, ERROR) == (p,)
    for trial, count in counts.items():
        contains(twist_band(p, trial, meter, TWIST), count)
    y = system.tilt(fresh, TILT)
    contains(tilt_band(mass, meter, TILT), y)
    contains(signed(y, ERROR, elapsed(clock(TILT), ERROR), meter), mass)
    # A fully occupied launch AND receiver Pauli-block the linear response.
    blocked = np.zeros_like(fresh)
    blocked[15] = 1
    assert len(decode(system.ports(blocked, TWIST), ERROR)) > 1


@pytest.mark.parametrize("kappa", [0., 1., 9.])
def test_transfer_with_a_reference(kappa):
    t = opened()
    d = .001
    full = []
    rng = np.random.default_rng(349)
    for mass in (8, 0):
        pair = physical(t, 2, 3, mass, Gauge(kappa=kappa))
        meter = instrument(csr_matrix(t), kappa, 18, 0, 1)
        ix = np.flatnonzero(pair.number == 4)
        state = np.zeros(len(pair.number), complex)
        state[ix] = rng.normal(size=len(ix)) + 1j*rng.normal(size=len(ix))
        state /= np.linalg.norm(state)
        np.testing.assert_array_equal(pair.transfer(pair.transfer(state)), state)
        count = pair.transfer_echo(state, d)
        power = meter.kinetic_square + mass**2
        contains(transfer_band(power, meter.second_derivative, d), count)
        full.append(second_moment(count, ERROR, elapsed(clock(d), ERROR), meter.second_derivative))
        contains(full[-1], power)
        centre = pair.levels(4)[0]
        gaps = [pair.levels(k)[0]-centre for k in (3, 5)]
        assert mass <= min(gaps) <= max(gaps) <= np.sqrt(power)
        assert gaps[0] == pytest.approx(gaps[1])
    contains(shift(*full), 8)


def test_pentagon_keeps_every_flux_and_measures_the_sign():
    g = load_sphere(1)
    t = panel(hopping(g), [0, 16, 12, 8, 4], 1)
    system = physical(t, 5, 3, 12, Gauge())
    assert system.generator.shape == (1024*ORDER,)*2
    assert (system.generator - system.generator.getH()).nnz == 0
    q = 3*(system.occupancy-1)
    q[:, 0] += 3*(5-system.number)
    assert not np.any((np.roll(system.fields, 1, axis=1)-system.fields-q) % ORDER)
    # Empty matter. Electric diagonal and both orientations of the plaquette.
    shift_link = np.roll(np.eye(ORDER), 1, axis=0)
    expected = np.diag(prices()[system.fields[:ORDER]].sum(axis=1)+1)
    expected -= (shift_link+shift_link.T)/2
    np.testing.assert_allclose(system.generator[:ORDER, :ORDER].toarray(), expected)
    state = system.launch()
    assert decode(system.ports(state, TWIST), ERROR) == (3,)
    assert abs(system.tilt(state, TILT)-.5-12*TILT) < 1e-7


def test_local_neutral_pulse_in_a_two_component_projection():
    # Use two identical copies of a spin projection, so the two numbers
    # are separately conserved. A transfer in X changes them by +1 and -1.
    spin = opened()[::2, ::2]
    t = np.kron(spin, np.eye(2))
    m = 8
    prediction = line([m, m], [3, 3], [1, -1], float((spin @ spin)[0, 0].real))
    for kappa in (0., 1., 40.):
        pair = physical(t, 2, 3, m, Gauge(kappa=kappa))
        ix = np.flatnonzero(pair.number == 4)
        energy, modes = np.linalg.eigh(pair.generator[ix][:, ix].toarray())
        psi = np.zeros(256, complex)
        psi[ix] = modes[:, 0]
        c = np.array([[0., 1.], [0., 0.]])

        def annihilate(i):
            return np.kron(np.eye(2**(7-i)), np.kron(c, np.diag(
                [(-1)**k.bit_count() for k in range(2**i)])))

        pulse = (annihilate(0)+annihilate(4)).T @ (annihilate(1)-annihilate(5))/2
        out = modes.conj().T @ (pulse @ psi)[ix]
        success = np.linalg.norm(out)**2
        assert prediction.success_floor <= success <= 1+1e-12
        weights = abs(out)**2/success
        gaps = energy-energy[0]
        assert weights[gaps < 2*m-1e-10].sum() < 1e-15
        contains(prediction.mean, weights @ gaps)
        amplitude = weights @ np.exp(-1j*prediction.quarter*gaps)
        assert abs(amplitude+1j) <= prediction.amplitude_error


def test_invalid_or_unresolved_measurements():
    assert decode(dict.fromkeys(RESIDUES, .1)) == RESIDUES
    with pytest.raises(ValueError):
        decode({3: .1})
    with pytest.raises(ValueError):
        line([12, 12], [3, 0], [1, -1], 6)
    with pytest.raises(ValueError):
        line([1, 1], [3, 3], [1, -1], 6)
    with pytest.raises(ValueError):
        elapsed(.5, ERROR)
    with pytest.raises(ValueError):
        clock(1)
