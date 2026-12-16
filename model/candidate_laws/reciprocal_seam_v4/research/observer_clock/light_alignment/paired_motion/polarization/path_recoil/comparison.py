"""Neutral calibration and an independent two-rail comparison of the moving addition."""

import numpy as np
from scipy.linalg import expm

from .. import motion
from ..fixed_fork import balance, spatial
from . import recoil

T = 64
STOPS = (23, 46)
# Fixed resting questions. The phase of the tag basis is shared across rails.
PROBES = np.array([[1., 1j], [np.sqrt(2), 0.]])/np.sqrt(2)


def detectors():
    return np.array([np.r_[v, phase*v]/np.sqrt(2) for v in PROBES
                     for phase in (1, -1, -1j, 1j)])


def rates(plane, bias, time):
    """Blank and loaded occupancies. Use the same high spectator seats for both."""
    h = plane.generator(bias)
    u = plane.read() @ expm(-1j*time*h)
    a, b = np.hsplit(u, 2)
    readers = detectors().T
    if bias == 0:
        blank = np.zeros((4, 4), complex)
    else:
        blank = plane.background(bias)+a @ a.conj().T
    loaded = blank+b @ b.conj().T/2
    return np.array([np.sum(readers.conj()*(z @ readers), axis=0).real
                     for z in (blank, loaded)])


def signal(hits):
    """Return real and imaginary parts from separate pairs of probabilities."""
    blank, loaded = hits/motion.COPIES
    p = (loaded-blank).reshape(2, 4)
    return (p[:, 0]-p[:, 1])+1j*(p[:, 2]-p[:, 3])


def neutral(plane, rng):
    counts = recoil.series(plane.rate*np.array([[0., 1.], [1., 0.]]), rng, neutral=True)
    scout = recoil.unfold(counts)
    if scout[1]*T >= np.pi/2:
        raise ValueError("Neutral transfer folded")
    interval = np.arcsin(recoil.amplitude(counts[-1]))/T
    if scout[0] > interval[1] or interval[0] > scout[1]:
        raise ValueError("Mismatched neutral transfer")
    terminal = recoil.observe(rng, rates(plane, 0., T))
    return dict(counts=counts, interval=interval, terminal=terminal)


def quadratures(z):
    return np.column_stack((z.real, z.imag))


def predict(bias, calibration, t):
    """Only the charge inverse and neutral counts enter this function."""
    m, dm = balance.radii(bias)
    s, ds = balance.radii(calibration["interval"])
    delta = np.hypot(dm, ds)
    energy = np.hypot(m, s)
    g = np.sin(t*energy)/energy
    unit = np.sin(T*s)*np.cos(T*s)
    if unit <= 0 or T*ds >= unit:
        raise ValueError("No neutral phase reference")
    gain = s*g*(np.cos(t*energy)+1j*m*g)/unit
    expected = gain*signal(calibration["terminal"])
    error = 2*t*delta+abs(gain)*(T*ds+2*np.sqrt(2)*recoil.ERR)
    error += 4*np.sqrt(2)*recoil.ERR
    return dict(energy=energy, spread=delta,
                transfer=(s*g)**2, transfer_error=t*delta+recoil.ERR,
                parked=(1+np.sin(t*energy))/2, parked_error=t*delta/2+recoil.ERR,
                signal=quadratures(expected), error=error)


def parked(tree, gain, rate, t, *, occupancy=3, shift=0.):
    """Full versus ground fork on two arms with the same lower inventory."""
    if occupancy not in (0, 3):
        raise ValueError("Compare the empty or full fork with its ground")
    block = tree.modes(gain, rate, shift)
    single = block[1:3, 1:3]
    ground = np.linalg.eigh(single)[1][:, 0]
    idle = np.vdot(ground, expm(-1j*t*single) @ ground)
    moved = np.exp(-1j*t*block[occupancy, occupancy])
    return (1-(idle.conj()*moved).imag)/2


def unpark(counts):
    """Unwrap by a one-count exposure before using the longer comparison."""
    one, longer = [np.arcsin(2*balance.interval(h)-1) for h in counts]
    if max(abs(one)) > 1.2 or max(abs(one))*STOPS[0] >= np.pi/2:
        raise ValueError("Parked frequency outside the short branch")
    result = np.array([max(one[0], longer[0]/STOPS[0]), min(one[1], longer[1]/STOPS[0])])
    if result[0] > result[1]:
        raise ValueError("Incompatible parked exposures")
    return result


def audit_price(tree, gain, rate, neutral_range, bias, rng, shift=0.):
    """Fresh clocks for the two separate prices, after the held tests."""
    counts = recoil.observe(rng, [[parked(tree, gain, rate, t, occupancy=n, shift=shift)
                                   for t in (1, STOPS[0])] for n in (3, 0)])
    added, hole = map(unpark, counts)
    centre = (added+hole)/2
    voltage = (added-hole[::-1])/2
    if centre[0] <= neutral_range[1] or bias[0] <= 0:
        raise ValueError("Cannot infer a positive root on these records")
    implied = np.sqrt(centre**2-neutral_range[::-1]**2)
    mismatch = centre-np.hypot(bias, neutral_range)[::-1]
    return dict(counts=counts, added=added, hole=hole, voltage=voltage,
                implied=implied, mismatch=mismatch)


def account(tree, gain, rate):
    """Price a ground fork, the reset and a single addition at fixed total charge."""
    modes = tree.modes(gain, rate)
    energy, frame = np.linalg.eigh(modes[1:3, 1:3])
    one = frame[:, 0]
    terminal = np.diag(modes)[1:3].real
    field = terminal.mean()-abs(one)**2 @ terminal
    exchange = -2*rate*(one[0].conj()*one[1]).real
    trunk = modes[3, 3].real-terminal.mean()+gain
    receipt = dict(terminal=field, exchange=exchange, trunk=trunk, holding=-gain)
    addition = modes[3, 3].real-energy[0]
    reset = terminal[0]-energy[0]
    if abs(sum(receipt.values())-addition) > 1e-12:
        raise ValueError("Check work of filling a moving mode")
    return dict(parts=receipt, addition=addition, reset_per_single=reset,
                supply_on_reset=modes[3, 3].real-terminal[0])


def check(plane, reversed_plane, tree, short, gain, t, forecast, rng):
    block = tree.modes(gain, plane.rate)[1:3, 1:3]
    bias = (block[1, 1]-block[0, 0]).real/2
    transfer = abs(expm(-1j*t*block)[1, 0])**2
    charged = recoil.observe(rng, rates(plane, bias, t))
    changed = recoil.observe(rng, rates(reversed_plane, bias, t))
    visible = quadratures(signal(charged))
    opposite = quadratures(signal(changed))
    hits = recoil.observe(rng, [transfer, parked(tree, gain, plane.rate, t),
                                parked(short, gain, plane.rate, t)])
    moving, waiting, control = hits/motion.COPIES
    if abs(moving-forecast["transfer"]) > forecast["transfer_error"]:
        raise ValueError("Missed the withheld motion")
    if abs(waiting-forecast["parked"]) > forecast["parked_error"]:
        raise ValueError("Missed the energy of the moving charge")
    if abs(control-forecast["parked"]) <= forecast["parked_error"]:
        raise ValueError("The shorter trunk escaped the energy test")
    if np.max(abs(visible-forecast["signal"])) > forecast["error"]:
        raise ValueError("The signed count prediction failed")
    if np.max(abs(opposite-forecast["signal"])) <= forecast["error"]:
        raise ValueError("The signed reader lost its control")
    return dict(forecast=forecast, counts=hits, charged=charged, reversed=changed,
                signal=visible, control=opposite)


def held(plane, reversed_plane, tree, short, gain, bias, rng):
    calibration = neutral(plane, rng)
    predictions = {t: predict(bias, calibration, t) for t in STOPS}
    np.testing.assert_allclose(plane.rate, reversed_plane.rate, atol=1e-12, rtol=0)
    np.testing.assert_allclose(plane.transfer.conj().T, reversed_plane.transfer,
                               atol=1e-12, rtol=0)
    bills = account(tree, gain, plane.rate)
    independent = spatial.bills(tree, gain, plane.rate)
    result = {}
    for t, forecast in predictions.items():
        if np.max(abs(independent-forecast["energy"])) > forecast["spread"]:
            raise ValueError("The two bills disagree with the charged inverse")
        result[t] = check(plane, reversed_plane, tree, short, gain, t, forecast, rng)
    return dict(calibration=calibration, account=bills, trials=result)
