"""An alternative coherent translation counter with compensated charged links."""

import numpy as np
from scipy.linalg import expm

from .....reciprocal_seam_v4.dynamics import RATE, WORK_PER_PHASE, PHASE_DENOMINATOR
from ..dipole import field
from ..dipole.return_path import LENGTH
from . import axes, window

DRESS = 9/PHASE_DENOMINATOR
TAU = .5
POWER = 192
LAG = 24
N = 2**44
RISK = 1e-10
ROOTS = (3, 0)
LONG = axes.RAYS[3]
TRANS = np.array([1., 0., 0.])


def generator(q, root=3, charge=True):
    """The six arguments probe the two measured triplets in unit edge increments."""
    phases = np.exp(1j*(window.DIRECTIONS @ q))
    h = np.diag(5*RATE+DRESS*charge*LENGTH[root]).astype(complex)
    h[field.LEFT, field.RIGHT] = -RATE*phases
    h[field.RIGHT, field.LEFT] = -RATE*phases.conj()
    return h


def minimum(root=3, charge=True):
    h = generator(np.zeros(6), root, charge).real
    values, vectors = np.linalg.eigh(h)
    w = vectors[:, 0]*np.sign(vectors[0, 0])
    if not np.all(w > 0):
        raise ArithmeticError("Broken connection")
    return values, w


def curvature(root=3, charge=True):
    """Eliminate all first-order changes of port phase by weighted least squares."""
    _, w = minimum(root, charge)
    scale = np.sqrt(w[field.LEFT]*w[field.RIGHT])[:, None]
    b = field.INCIDENCE.T * scale
    measured = window.DIRECTIONS * scale
    currents = measured-b @ np.linalg.lstsq(b, measured, rcond=None)[0]
    return 2*RATE*currents.T @ currents


def characteristic(q, root, charge, uniform):
    """Average two signs over a random number of matched comparison intervals."""
    h = generator(q, root, charge)
    psi = np.ones(12)/np.sqrt(12) if uniform else np.eye(12)[root]
    u = expm(-1j*TAU*h)
    # Binomial(2*POWER,1/2) − POWER plus LAG. Negative stops conjugate the sign.
    weight = (2*np.eye(12)+u+u.conj().T)/4
    value = np.vdot(psi, np.linalg.matrix_power(u, LAG) @ np.linalg.matrix_power(weight, POWER) @ psi)
    return value


def estimate(q, root, charge, uniform, stream):
    """Recover a phase from binomial interferometer counts. No eigenvector or frequency input."""
    norm = np.max(abs(window.DIRECTIONS @ q))
    if norm > .16:
        raise ValueError("Phase outside the reserved band")
    signal = characteristic(q, root, charge, uniform)
    rng = np.random.default_rng([2026120113, 74, root, int(charge), int(uniform), stream])
    mean = np.array([signal.real, signal.imag])
    if abs(signal) > 1+2e-11:
        raise ArithmeticError("Invalid interference probabilities")
    rates = rng.binomial(N, np.clip((1+mean)/2, 0, 1))/N
    real, imag = 2*rates-1
    sample = real+1j*imag
    # The nonconstant eigenvalues move by at most 5*RATE*norm.
    gap = RATE*(5-np.sqrt(5))-5*RATE*norm
    top = 10*RATE+3*DRESS
    tail = max(abs(np.cos(TAU*gap/2)), abs(np.cos(TAU*top/2)))**(2*POWER)
    error = 2*np.sqrt(2)*(np.sqrt(np.log(2/RISK)/(2*N))+2e-11)+tail
    if abs(sample) <= error:
        raise ArithmeticError("Insufficient contrast")
    stop = TAU*LAG
    center = -np.angle(sample)/stop
    radius = np.arcsin(error/abs(sample))/stop
    if stop*(1.5*DRESS+5*RATE*norm**2/2)+2*radius*stop >= np.pi:
        raise ArithmeticError("Unresolved alias")
    return float(center), float(radius)


def slopes(root, charge, uniform):
    """Held comparisons along, across and orthogonal to the recorded slow triplet."""
    baseline, radius = estimate(np.zeros(6), root, charge, uniform, 0)
    d = .12
    response = []
    for m, axis in enumerate((LONG, TRANS, np.cross(LONG, TRANS)), start=1):
        for other in (0, 1):
            q = np.zeros(6)
            q[other*3:other*3+3] = d*axis
            shifted, err = estimate(q, root, charge, uniform, 2*m+other)
            response.append((2*(shifted-baseline)/d**2, 2*(radius+err)/d**2))
    return dict(root=root, charge=charge, uniform=uniform, phase=baseline,
                error=radius, slopes=response)


if __name__ == "__main__":
    for charged in (True, False):
        spectrum, mode = minimum(charge=charged)
        print(spectrum, mode, spectrum[0]*WORK_PER_PHASE, curvature(charge=charged))
        for site in ROOTS:
            for launch in (True, False):
                print(slopes(site, charged, launch))
