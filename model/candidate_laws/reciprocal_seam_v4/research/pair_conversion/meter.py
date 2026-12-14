"""Read the comparison from binary reports. No link prices or generator enter."""

from math import asin

import numpy as np
from scipy.linalg import eigh


# A zero-stop check, three delays and a one-count difference at each delay.
STEP = 27
STOPS = sorted({abs(k * STEP + s) for k in range(4) for s in (-1, 0, 1)})


def fringe(table):
    p = np.asarray(table, dtype=float)
    if p.shape != (2, 4) or not np.all((0 <= p) & (p <= 1)):
        raise ValueError("Expected eight binary probabilities")
    x, y = p @ np.array([1, 1j, -1, -1j])
    return 5 * (x - y)


def moments(records, tolerance):
    """Cancel the common string and source phase with the matched idle trial."""
    out = {}
    for t in STOPS:
        idle, active = map(fringe, records[t])
        if abs(abs(idle) - 1) > tolerance or abs(active) > 1 + tolerance:
            raise ValueError("Missing or inconsistent interference")
        out[t] = active * idle.conjugate()
    if abs(out[0] - 1) > tolerance:
        raise ValueError("Failed zero-stop comparison")
    return out


def forms(values):
    def z(t):
        if t == 0:
            return values[0].real
        return values[t] if t > 0 else values[-t].conjugate()

    def gram(offset):
        return np.array([[z(STEP*(j-i) + offset) for j in range(4)] for i in range(4)])

    g = gram(0)
    return g, (gram(1) - gram(-1)) / (2j)


def read(records, error=1e-10):
    """Infer four frequencies on the declared branch and enclose the lowest.

    Error is an absolute bound on each supplied probability. The gap bound
    uses the two Hermitian forms, allowing perturbations in both.
    """
    if not 0 <= error < 1e-4:
        raise ValueError("Invalid probability allowance")
    tolerance = 60 * error + 1e-12
    g, s = forms(moments(records, tolerance))
    perturbation = 4 * tolerance
    if np.linalg.eigvalsh(g)[0] <= perturbation:
        raise ValueError("Four lines are unresolved")
    eigen, vectors = eigh(s, g)
    if np.max(abs(eigen)) >= 1:
        raise ValueError("Unresolved frequency branch")
    frequencies = np.arcsin(eigen)
    weights = abs(vectors.conj().T @ g[:, 0])**2

    # For every |x| <= 1 the true pencil differs by at most 2*perturbation.
    # A positive lower test and a negative upper witness bracket its first zero.
    def bracket(offset):
        low, high = -1., 1.
        for _ in range(48):
            x = (low + high) / 2
            if np.linalg.eigvalsh(s - x*g)[0] > offset:
                low = x
            else:
                high = x
        return low, high

    lo = bracket(2 * perturbation)[0]
    hi = bracket(-2 * perturbation)[1]
    if lo <= -1 or hi >= 1 or hi >= 0:
        raise ValueError("Positive gap is unresolved")
    return (-asin(hi), -asin(lo)), frequencies, weights


def predict(idle, t, frequencies, weights, sides):
    return fringe(idle) * (weights @ np.exp(1j*t*frequencies))**sides
