"""Check the charge reads, occupied work and spin inference by separate routes."""

import numpy as np
import pytest
from scipy.linalg import expm

from .. import loop, motion, supply, transport
from ..test_polarization import star
from . import bank, calibration, echo, pulse


def release():
    ports = transport.build(star(), True)
    h = transport.hamiltonian(ports.operator(), supply.price((-2, -1)))
    return ports, h


def test_reversal_and_uniform_price():
    p, h = release()
    r = pulse.reversal(p.operator()).toarray()
    u = expm(-1j*h.toarray())
    np.testing.assert_allclose(r @ u @ r.conj().T, u.conj().T, atol=1e-13)
    # A uniform price on this array survives reversal unless compensated.
    shift = 6/108
    charged = np.exp(-1j*shift)*u
    rev = r @ charged @ r.conj().T
    np.testing.assert_allclose(rev @ charged, np.exp(-2j*shift)*np.eye(len(u)), atol=1e-13)
    assert np.linalg.norm(rev @ charged-np.eye(len(u))) > 1


def test_counted_clock_against_relative_bias():
    p, h = release()
    src, _ = pulse.ends(p)
    rng = np.random.default_rng(59)
    for shift in (0., 1/108):
        trial = echo.clock(h.toarray()+shift*np.eye(len(src)), src, np.eye(2), rng)
        lo, hi = trial["interval"]
        assert lo < 1/36+shift < hi
        if shift:
            assert lo > 1/36
    # The independent opposite rail at the same two shifts has the same half-gap.
    for bias in ((-3, 0), (-2, 1)):
        lo, hi = supply.price(bias)
        assert np.isclose((hi-lo)/2, 9/108)


def test_full_difference_pulse_and_slope():
    p, h = release()
    upper, lower = pulse.ends(p)
    u = expm(-1j*h.toarray())
    signals = pulse.observed(p)
    limit = pulse.error(p)["slope"]
    for axis, measured in zip(pulse.DIRECTIONS, signals["slope"], strict=True):
        x = np.tile(p.positions @ axis, 8)
        derivative = 1j*(lower.conj().T @ (u*(x[None, :]-x[:, None])) @ upper)
        assert np.linalg.norm(measured-pulse.PITCH*derivative/3, 2) < limit
    assert np.max(abs(pulse.observed(p, vector=False)["full"])) < 1e-13
    # An arbitrary common phase multiplies all transfers and leaves their rates invariant.
    kick = pulse.PITCH*pulse.MIXED
    ref = pulse.matrix(p, h, kick)
    changed = pulse.matrix(p, h, kick, lambda a, b: np.exp(-.6j)*u @ b)
    np.testing.assert_allclose(changed, np.exp(-.6j)*ref, rtol=0, atol=1e-13)


def test_calibration_without_tag_addresses():
    p, _ = release()
    z = pulse.observed(p)["slope"]
    out = calibration.trial(z, np.random.default_rng(13), pulse.error(p)["slope"])
    gram = np.einsum("ijk,ljk->il", z.conj(), z).real/2
    assert np.all(abs(out["gram"]-gram[:3, :3]) <= out["radius"])
    assert np.all(out["error"] < out["combined"])
    with pytest.raises(ValueError):
        calibration.predict(gram, 0*gram, 0.)
    with pytest.raises(ValueError):
        calibration.predict(np.ones((3, 3)), np.eye(3)*1e-6, 0.)
    with pytest.raises(ValueError):
        calibration.amplify(.01, 2)
    with pytest.raises(ValueError):
        echo.match(1e-5)


def test_populated_paths_and_controller():
    assert loop.three().operator().shape == (12, 12)
    replay = bank.compare()
    for key in ("delivered", "background", "returned", "work"):
        assert abs(replay[key]) < 1e-9
    assert replay["variation"] > 1000
    assert replay["steps"] == 24626
    assert abs(replay["bills"]["count"]) < 1e-9


def test_spin_from_charge_and_commuting_control():
    rng = np.random.default_rng(77)
    p, h = release()
    signals = pulse.observed(p)
    # This isolated star cannot power the trimmed transfer with the
    # reduced gradients. Keep the failed setting alongside the full pulse.
    weak = calibration.trial(signals["half"], np.random.default_rng(77))
    with pytest.raises(ValueError, match="cannot complete"):
        echo.make(signals["half"], weak, np.random.default_rng(272))
    z = signals["full"]
    records = calibration.trial(z, rng)
    result = echo.trial(z, records, rng, h, pulse.ends(p)[0])
    assert result["rates"]["order"] > .999
    assert result["rates"]["twice"] > .999
    assert result["certificate"]["second"] < .005
    equal, opposite = result["rates"]["same"], result["rates"]["opposite"]
    np.testing.assert_allclose(equal, [0., .25, .75], atol=1e-7)
    np.testing.assert_allclose(opposite, [.125, .125, .75], atol=1e-7)
    # Each turn separately has the sign. Joint order fails for commuting phases.
    fake = echo.sequence([np.eye(2), 1j*np.diag([1., -1.]), -np.eye(2)])
    assert abs(fake["twice"]-1) < 1e-14 and abs(fake["other"]-1) < 1e-14
    assert fake["order"] == 0
    with pytest.raises(ValueError):
        echo.certify(dict(twice=motion.COPIES, other=motion.COPIES, order=0), 0.)


def test_exchange_order_independent_of_spin_fixture():
    # Build the same four-mode mixer out of adjacent scalar splitters
    # and the physical crossing of the middle two modes.
    swap = supply.wires.interchange(supply.wires.turns.sparse())
    adjacent = np.kron(np.kron(np.eye(2), swap), np.eye(2))
    beam = np.array([[1., 1.], [1., -1.]])/np.sqrt(2)
    mixer = np.eye(4)
    mixer[1:3, 1:3] = beam[::-1, ::-1]
    mixer[3, 3] = np.linalg.det(beam)
    joined = adjacent @ np.kron(mixer, mixer) @ adjacent
    for i, j, expected in ((10, 5, 0.), (9, 6, .5)):
        for state in (i, j):
            assert abs(sum(abs(joined[[3, 12], state])**2)-expected) < 1e-13
