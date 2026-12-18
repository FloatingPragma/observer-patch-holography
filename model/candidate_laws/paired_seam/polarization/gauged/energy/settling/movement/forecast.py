"""Finite forecasts for the same final readout with and without intermediate checks."""

from math import ceil, floor, log, pi

import numpy as np

from ......reader import Band


CHECKS = 2**44


def evolve(matrix, ticks):
    """Scaled degree-18 expansion with at most sixteen squarings."""
    norm = np.linalg.norm(matrix, np.inf)*ticks
    if not 0 <= norm <= 8192:
        raise ValueError("Outside the propagation bound")
    power = 0
    while norm > .125:
        power += 1
        norm /= 2
    arg = -1j*(ticks/(1 << power))*matrix
    identity = np.eye(len(matrix))
    u = identity
    for degree in range(18, 0, -1):
        u = identity+arg @ u/degree
    for _ in range(power):
        u = u @ u
    return u


def appointments(block):
    """Half a beat of the two lower frequencies. Cover changes in the calibration."""
    midpoint, radius = block.matrices()
    values, vectors = np.linalg.eigh(midpoint)
    if (np.linalg.norm(midpoint @ vectors-vectors*values) > 1e-12
            or np.linalg.norm(vectors.T @ vectors-np.eye(4)) > 1e-12):
        raise ArithmeticError("Unresolved frequency comparison")
    gap = values[1]-values[0]
    # The forecast matrix covers both the true entries and reported midpoints.
    pad = 2*radius+1e-10
    if gap <= pad:
        raise ValueError("Lower frequencies overlap")
    earliest = floor(pi/(gap+pad)+.5)
    latest = floor(pi/(gap-pad)+.5)
    if earliest < 1 or latest-earliest > 64:
        raise ValueError("No short appointment range")
    return range(earliest, latest+1)


def leakage(homes, ticks, tick_bound, checks):
    """Amplitude error includes paths that fail the spectator comparisons."""
    if (type(checks) is not int or checks < 1 or homes < 1 or not 0 < tick_bound < .1
            or ticks <= 0):
        raise ValueError("Invalid exposure")
    return 20000*homes*(ticks*tick_bound)**2/checks


def probability(amplitude, error):
    return Band(float(max(0., amplitude-error)**2), float(min(1., amplitude+error)**2))


def direct(block, homes, tick_bound):
    """Read once at the end of one short exposure. Use no matrix exponential."""
    ticks = 1/(32768*homes)
    midpoint, radius = block.matrices()
    upper = np.linalg.norm(midpoint, np.inf)+radius
    error = leakage(homes, ticks, tick_bound, 1)+(ticks*upper)**2/2
    changed = probability(ticks*block.hop.low, error+ticks*(block.hop.high-block.hop.low))
    restored = probability(0., error)
    return {"tick_fraction": ticks, "changed": changed, "restored": restored}


def visit(block, homes, tick_bound, ticks, checks):
    matrix, radius = block.matrices()
    error = ticks*radius+leakage(homes, ticks, tick_bound, checks)+1e-7
    column = evolve(matrix, ticks)[:, 0]
    return {"ticks": ticks, "checks": checks, "amplitude_error": error,
            "restored": probability(abs(column[2]), error),
            "changed": probability(abs(column[3]), error),
            "arrival": probability(np.linalg.norm(column[2:]), error)}


def confinement(block, homes, tick_bound, ticks):
    """Any initial parity, any duration up to ticks, with CHECKS comparisons."""
    matrix, radius = block.matrices()
    _, vectors = np.linalg.eigh(matrix)
    nearest = np.argsort(np.linalg.norm(vectors[2:], axis=0))[:2]
    s = vectors[:, nearest] @ vectors[:, nearest].T
    # Any S works. Small commutator and small subspace mismatch give a useful result.
    mismatch = np.linalg.norm(s[2:])+np.linalg.norm((np.eye(4)-s)[:, :2])
    drift = np.linalg.norm(matrix @ s-s @ matrix)+radius
    bound = mismatch+ticks*drift+leakage(homes, ticks, tick_bound, CHECKS)+1e-7
    return float(min(1., bound)**2)


def contest(blocks, homes, tick_bound):
    """Same appointment and checks for all three preparations, including the null."""
    slots = appointments(blocks[5])
    trials = [visit(blocks[5], homes, tick_bound, k, CHECKS) for k in slots]
    low = min(row["restored"].low for row in trials)
    upper = {i: confinement(blocks[i], homes, tick_bound, slots[-1]) for i in (0, -5)}
    margin = low-max(upper.values())
    out = {"appointments": (slots[0], slots[-1]), "checks": CHECKS,
           "restored_lower": low, "arrival_upper": upper,
           "one_tick": visit(blocks[0], homes, tick_bound, 1, 2**25),
           "unfiltered": direct(blocks[0], homes, tick_bound)}
    if margin > 0:
        out.update(threshold=low-margin/2, trials_per_setting=ceil(2*log(3/.01)/margin**2))
    return out
