"""Recover a complete clock spectrum from unlabelled finite counter outcomes."""

from math import ceil, log, pi

import numpy as np


TICKS = 2**24
SHOTS = 2**16
CUT = ceil(.0035*SHOTS)
RADIUS = 16
STEP = 1/3
# Simultaneous allowance across the main clock, controls and held comparator.
MAX_PANELS = 8


def kernel(distance, size):
    """Probability of one Fourier port at signed offset in bins."""
    return (np.sinc(distance)/np.sinc(distance/size))**2


def proposals(rng, length):
    """Mass 1/3 at zero, 1/(3k(k+1)) on each of +k, -k for k >= 1."""
    sign = rng.integers(-1, 2, length)
    # Large values are outside the register and always rejected.
    return sign*np.floor(1/np.maximum(1-rng.random(length), 1/(TICKS+1))).astype(int)


def sample_bins(frequencies, rng, shots=SHOTS, size=TICKS):
    """Simulate a uniform sharp-site mixture followed by a clock measurement.

    The eigenline index is marginalized before any data enter the decoder.
    A trace mixture weights every dimension equally, including degeneracies.
    """
    if size < 4 or size % 2 or size > TICKS:
        raise ValueError("Choose an even Fourier register up to the configured size.")
    coordinates = np.asarray(frequencies, float)*STEP*size/(2*pi)
    if coordinates.ndim != 1 or not coordinates.size or not np.isfinite(coordinates).all():
        raise ValueError("Expected finite clock frequencies.")
    values = []
    remaining = shots
    while remaining:
        n = max(512, min(7*remaining, 2**17))
        center = rng.choice(coordinates, n)
        base = np.rint(center).astype(int)
        k = proposals(rng, n)
        active = (k >= -size//2) & (k < size//2)
        r = abs(k[active]).astype(float)
        # 6 times the proposal density dominates the Fourier port probability.
        envelope = 2/np.maximum(1, r*(r+1))
        bins = base[active]+k[active]
        y = kernel(bins-center[active], size)/envelope
        if np.max(y, initial=0.) > 1+1e-10:
            raise ArithmeticError("The rejection bound failed.")
        keep = bins[rng.random(len(y)) < y][:remaining]
        values.append(keep % size)
        remaining -= len(keep)
    return np.concatenate(values)


def tail_bound():
    """Family-wise false-line bound under independent repetitions."""
    p = 1/(4*RADIUS**2)
    q = CUT/SHOTS
    divergence = q*log(q/p)+(1-q)*log((1-q)/(1-p))
    return MAX_PANELS*TICKS*np.exp(-SHOTS*divergence)


def recover(bins, dimension):
    """Return frequencies and simultaneous radius or abstain on missing lines.

    The caller must bound the true spectrum to the central half of the clock.
    No expected separations, energies, weights or spatial labels are used.
    """
    x = np.asarray(bins)
    if (x.shape != (SHOTS,) or not np.issubdtype(x.dtype, np.integer)
            or np.any(x < 0) or np.any(x >= TICKS) or dimension < 1):
        raise ValueError("Expected a complete bank of Fourier readings.")
    if tail_bound() >= .01:
        raise ArithmeticError("Insufficient independent readings.")
    locations, counts = np.unique((x+TICKS//2) % TICKS-TICKS//2, return_counts=True)
    elected = []
    for i in np.argsort(-counts):
        if counts[i] < CUT:
            break
        k = int(locations[i])
        if abs(k) >= TICKS//4+RADIUS:
            raise ValueError("Outside calibrated clock band.")
        if all(abs(k-other) > 2*RADIUS for other in elected):
            elected.append(k)
    if len(elected) != dimension:
        raise ValueError(f"Resolved {len(elected)} of {dimension} lines.")
    scale = 2*pi/(TICKS*STEP)
    return np.array(sorted(elected))*scale, RADIUS*scale
