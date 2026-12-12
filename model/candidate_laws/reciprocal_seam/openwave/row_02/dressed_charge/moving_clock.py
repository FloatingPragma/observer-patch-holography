"""Following opposite-band interference with the measured current on a 66-site arm."""

import argparse
from math import atan2, cos, factorial, pi, sin, sqrt

import numpy as np

from . import band_current as arm

SHOTS = 2**32
RANKS = (1, 11, 22)
FIRST = 32
WINDOW = slice(FIRST, FIRST+6)
TIMES = np.arange(13)/3


def boundary():
    """Path amplitudes at sites 32 to 37, rescaled by sqrt(33), through time four."""
    d = 28
    return 4*sqrt(2) * 4**d/factorial(d) / (1-4/(d+1))


class Reader:
    """Conditional frequencies. A seeded replay also counts all failed heralds."""

    def __init__(self, rng=None):
        self.rng = rng
        self.accepted = self.failed = 0

    def read(self, p, keep):
        if not (np.all((0 <= p) & (p <= 1)) and np.all((0 < keep) & (keep <= 1))):
            raise ValueError("Invalid detector probability")
        if self.rng is None:
            return p
        self.accepted += SHOTS*np.size(p)
        self.failed += int(np.sum(self.rng.negative_binomial(SHOTS, keep)))
        return self.rng.binomial(SHOTS, p)/SHOTS


def release(rank, gain, ray):
    """Both open ends and all signed tree energies, with the common phase removed."""
    k = pi/2 + pi*rank/66
    launch = np.exp(1j*k*arm.INDEX)*np.array(ray)[arm.INDEX % 2]/sqrt(33)
    values, modes = arm.spectrum(gain)
    history = (np.exp(-1j*TIMES[:, None]*values)*(modes.T @ launch)) @ modes.T
    return history


def calibrate(rank, gain, meter):
    """Prepare a real eigenray from two local conditional frequencies."""
    a, b = release(rank, gain, (1, 0))[9, FIRST:FIRST+2]
    keep = abs(a)**2+abs(b)**2
    p = meter.read(abs(b)**2/keep, keep)
    demodulated = (a.conjugate()*b*np.exp(-1j*(pi/2+pi*rank/66))).real
    q = meter.read(.5+demodulated/keep, keep)-.5
    if p < .001 or np.hypot(p, q) < .009:
        raise ValueError("Unresolved rotation axis")
    theta = atan2(p, q)/2
    return cos(theta), sin(theta)


def current(history, meter):
    """Count the charge that crosses 5017 to 5019 on separate releases."""
    initial, final = [meter.read(np.sum(abs(row[FIRST+1:])**2), 1.) for row in history[[0, -1]]]
    return 66*(final-initial)/4


def phase_records(plus, minus, meter):
    """Read control X and minus Y, conditional on one reported charge position."""
    keep = (abs(plus)**2+abs(minus)**2)/2
    cross = plus*minus.conjugate()/keep
    x = meter.read((1+cross.real)/2, keep)
    y = meter.read((1+cross.imag)/2, keep)
    return (2*x-1)+1j*(2*y-1)


def follow(z, speed):
    """Use only the two quadratures and measured drift to reconstruct the clock."""
    if not 0 <= speed <= 1 or z.shape != (13, 6) or np.min(abs(z)) < .4:
        raise ValueError("No trackable clock")

    def turn(a, b):
        delta = np.angle(b*a.conjugate())
        if np.max(abs(delta)) >= 2.5:
            raise ValueError("Outside resolved phase branch")
        return delta

    p = turn(z[0, 0], z[0, 1])/2
    stationary = turn(z[:-1, 0], z[1:, 0]).sum()
    index = np.floor(speed*TIMES).astype(int)
    moving = z[np.arange(len(TIMES)), index]
    phase = turn(moving[:-1], moving[1:]).sum()
    last = index[-1]
    phase += (4*speed-last)*turn(moving[-1], z[-1, last+1])
    energy, omega = -stationary/8, -phase/8
    if min(p, energy, omega) <= 0:
        raise ValueError("Incompatible signs")
    return dict(p=p, energy=energy, speed=speed, omega=omega,
                rest=sqrt(energy*omega), speed_squared=energy*speed/p)


def panel(rank, gain, meter):
    rays = [calibrate(r, gain, meter) for r in (rank, -rank)]
    pair = [release(r, gain, ray) for r, ray in zip((rank, -rank), rays, strict=True)]
    left, right = [current(history, meter) for history in pair]
    if abs(left-right) > .0142:
        raise ValueError("Currents disagree")
    z = phase_records(pair[0][:, WINDOW], pair[1][:, WINDOW], meter)
    return follow(z, (left+right)/2)


def report():
    sampled = Reader(np.random.default_rng(50175019))
    for gain in (1, .5):
        for rank in RANKS:
            for tag, meter in (("mean", Reader()), ("sample", sampled)):
                result = panel(rank, gain, meter)
                print(gain, rank, tag, {k: round(float(x), 8) for k, x in result.items()})
    print("Accepted", sampled.accepted, "failed", sampled.failed)


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    report()
