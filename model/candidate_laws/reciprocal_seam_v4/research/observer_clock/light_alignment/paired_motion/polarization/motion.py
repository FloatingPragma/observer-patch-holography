"""Finite charge frequencies and spectral interpolation on a measured chart."""

from math import log, sqrt

import numpy as np
from scipy.fft import dct

COPIES = 2**38
RISK = .0001


def interpolate(q, inputs, limit, gap, stop, nodes):
    """Propagate the packet by the forward Chebyshev recurrence from the inferred gap."""
    t = np.arange(nodes)
    x = limit**2*np.cos(np.pi*(t+.5)/(2*nodes))**2
    c = dct(np.exp(-1j*stop*np.sqrt(x+gap**2)), type=2)/nodes
    prev = inputs
    adj = q.conj().T.tocsr()

    def scale(u):
        return (2/limit**2)*(q @ (adj @ u))-u

    wave = scale(prev)
    out = c[0]*prev/2+c[1]*wave
    for j in range(2, nodes):
        prev, wave = wave, 2*scale(wave)-prev
        out += c[j]*wave
    np.testing.assert_allclose(np.vdot(out, out), 1., atol=2e-8, rtol=0)
    return out


def draw(rng, probability):
    if np.min(probability) < -1e-10 or np.max(probability) > 1+1e-10:
        raise ValueError("Check detector calibration")
    return rng.binomial(COPIES, np.clip(probability, 0., 1.))


def pad():
    return sqrt(log(2/RISK)/(2*COPIES))
