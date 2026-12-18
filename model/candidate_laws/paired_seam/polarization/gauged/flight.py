"""Sparse forecast from a local frequency interval and a clock interval."""

from math import exp, sqrt

import numpy as np
from scipy.fft import dct

from ...reader import Band


def probabilities(t, b, mass, duration, samples=80):
    """Three weak response kernels on [0,b] for the eigenvalues of T squared."""
    lower = mass**2 - b/8
    if not lower > 0 or mass <= 0 or duration < 0:
        raise ValueError("The chosen interpolation ellipse crosses the square root")
    factor = max(1., mass/sqrt(lower), sqrt(b/lower))
    # Analyticity on the ellipse of radius two. Include the alias tail.
    if 8*factor*exp(duration*3*b/(16*sqrt(lower)))*2.**(-samples) > 1e-12:
        raise ValueError("Increase sample count to resolve the flight")
    grid = np.cos(np.pi*(np.arange(samples)+.5)/samples)
    energy = np.sqrt(mass**2 + (b/2)*(grid+1))
    phase = np.exp(1j*duration*(energy-mass))
    coefficients = dct([phase, phase/energy, phase*mass/energy], type=2, axis=1)/samples
    coefficients[:, 0] /= 2
    source = np.zeros((t.shape[0], 2), complex)
    source[:2] = np.eye(2)

    def advance(x):
        return (2/b)*(t @ (t @ x)) - x

    previous, term = source, advance(source)
    result = (coefficients[:, 0, None, None]*previous +
              coefficients[:, 1, None, None]*term)
    for row in coefficients[:, 2:].T:
        previous, term = term, 2*advance(term)-previous
        result += row[:, None, None]*term
    result[1] = t @ result[1]
    out = (abs(result.reshape(3, -1, 2, 2))**2).sum(axis=(0, 2, 3))/4
    if abs(out.sum()-1) > 1e-10:
        raise ArithmeticError("Lost removal probability")
    return out


def predict(t, b, shift, elapsed):
    """Bound each receiver amplitude before squaring. Drop a common rest phase."""
    if shift.low <= 0 or elapsed.low < 0:
        raise ValueError("Need a positive mixing bound and a calibrated interval")
    mass = sum(shift)/2
    duration = sum(elapsed)/2
    centre = probabilities(t, b, mass, duration, samples=80 if duration <= 9 else 128)
    dm = (shift.high-shift.low)/2
    dt = (elapsed.high-elapsed.low)/2
    top = sqrt(shift.low**2+b)
    error = sqrt(2)*(dm*(elapsed.high*(1-shift.low/top)+1/(4*shift.low))
                     + dt*(top-shift.low)) + 1e-10
    return [Band(max(0., sqrt(p)-error)**2, min(1., (sqrt(p)+error)**2)) for p in centre]
