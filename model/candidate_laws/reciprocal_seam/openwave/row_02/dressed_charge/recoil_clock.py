"""An energy-increment inverse and an independent additivity test on the same pair."""

from functools import cache
import json
from math import atan2, cos, sin, sqrt

import numpy as np
from scipy.linalg import eigh_tridiagonal

from . import impulse

SHOTS = 2**34
K_ERROR = .000022
CELL = slice(32, 34)
RAY = (1/sqrt(2), 1/sqrt(2))


class Meter:
    def __init__(self, rng=None):
        self.rng = rng
        self.failures = self.settings = 0

    def frequency(self, p, keep=1.):
        if not (0 <= p <= 1 and 0 < keep <= 1):
            raise ValueError("Invalid probability")
        self.settings += 1
        if self.rng is None:
            return p
        self.failures += int(self.rng.negative_binomial(SHOTS, keep))
        return self.rng.binomial(SHOTS, p)/SHOTS


@cache
def spectrum(upper, gain):
    squares = impulse.programme()[3 if upper else 0]
    diagonal = np.array(squares)/36+gain
    diagonal[[0, -1]] -= gain/2
    return eigh_tridiagonal(diagonal, np.full(65, -gain/2))


def flight(n, upper, gain, ray):
    """Propagate the complete guide at zero, nine and twelve comparisons."""
    values, modes = spectrum(upper, gain)
    carrier = (1j)**impulse.SITE * impulse.pulse(n, upper)
    start = carrier*np.array(ray)[impulse.SITE % 2]/sqrt(33)
    history = (np.exp(-1j*np.outer([0., 3., 4.], values))*(modes.T @ start)) @ modes.T
    return history, carrier


def calibrate(n, gain, meter):
    # The odd fraction and a demodulated bond quadrature determine the launch angle.
    history, carrier = flight(n, False, gain, (1., 0.))
    a, b = history[1, CELL]*carrier[CELL].conj()
    keep = abs(a)**2+abs(b)**2
    p = meter.frequency(abs(b)**2/keep, keep)
    q = meter.frequency(.5+(a.conjugate()*b).real/keep, keep)-.5
    if np.hypot(p, q) < .012:
        raise ValueError("Unresolved rotation")
    angle = atan2(p, q)/2
    return cos(angle), sin(angle)


def probe(n, upper, gain, ray):
    history, carrier = flight(n, upper, gain, ray)
    amplitude = np.vdot(carrier[CELL]*ray, history[1, CELL])
    return amplitude, [np.sum(abs(row[33:])**2) for row in history[[0, 2]]]


def reading(n, upper, gain, meter):
    """Compare phases of the same tag with and without acceleration."""
    ray = RAY if upper else calibrate(n, gain, meter)
    moving, banks = probe(n, upper, gain, ray)
    rest, _ = probe(0, upper, gain, RAY if upper else (1., 0.))
    keep = (abs(moving)**2+abs(rest)**2)/2
    z = moving*rest.conjugate()/keep
    x = 2*meter.frequency((1+z.real)/2, keep)-1
    y = 2*meter.frequency((1+z.imag)/2, keep)-1
    if np.hypot(x, y) < .99 or not 0 < -atan2(y, x) < 3:
        raise ValueError("Unresolved kinetic phase")
    start, end = [meter.frequency(value) for value in banks]
    return -atan2(y, x)/3, 66*(end-start)/4


def infer(momentum, kinetic):
    if min(momentum, kinetic) <= K_ERROR:
        raise ValueError("Zero recoil")
    def inverse(p, k):
        return float((p*p-k*k)/(2*k))

    return [inverse(momentum+err, kinetic-err) for err in (-K_ERROR, K_ERROR)]


def run(meter):
    panels = []
    for n in (1, 9, 18):
        p, speed = reading(n, True, 1., meter)
        for gain in (1., .5):
            k, v = reading(n, False, gain, meter)
            panels.append(dict(holds=n, gain=gain, neutral=p, kinetic=k, speed=speed,
                               velocity=v, matched=infer(p, k), linear=infer(n/18, k)))
    return panels


if __name__ == "__main__":
    meter = Meter(np.random.default_rng(2669335))
    print(json.dumps(dict(mean=run(Meter()), samples=run(meter), settings=meter.settings,
                          rejected=meter.failures), indent=2, allow_nan=False))
