"""Bound the withheld pitch probabilities from the two recoil intervals."""

from math import sqrt

import numpy as np
from scipy.linalg import eigh

from . import collision as c
from .inference import BAND


def enclose(n, pitch, estimate):
    """Enclose kinetic energy and the coincidence tap throughout the fitted box."""
    p, q = c.aperture(pitch)
    v2 = (2**n*np.sin(c.pitches(n, p)))**2
    z = estimate["shape"][:, None]

    def denominator(t):
        return np.sqrt(t)+np.sqrt(t+(1-t)*v2)

    # Concave denominator. The maximum can be strictly inside the interval.
    boundary = denominator(z)
    high = boundary.max(axis=0)
    interior = np.divide(1., v2-1, out=np.zeros_like(v2), where=v2 > 1)
    peak = np.clip(interior, z[0], z[1])
    high = np.maximum(high, denominator(peak))
    a, b = estimate["scale"]
    rise = np.stack((a*v2/high, b*v2/boundary.min(axis=0)))
    # The parity overlap increases with rest price / speed.
    u = np.sqrt(.5+.5*np.sqrt(z/(z+(1-z)*v2)))
    if estimate["price"][0] < .15:
        raise ValueError("Aperture bound needs a resolved rest term above .15")
    spread = 3*BAND+1e-12
    tap = (u+np.array([-spread, spread])[:, None])/sqrt(c.LENGTH)
    mark = c.neutral(n, c.pitches(n, q))
    return p, q, mark, rise, tap


def gradient(basis, levels, initial, observed, time):
    """Real gradient of the terminal probability w.r.t. a real symmetric generator."""
    a = basis.T @ initial
    b = basis.T @ observed
    mid = (levels[:, None]+levels[None, :])/2
    d = (levels[:, None]-levels[None, :])/2
    kernel = -1j*time*np.exp(-1j*time*mid)*np.sinc(time*d/np.pi)
    g = 2*np.real(kernel*b.conj()[:, None]*a[None, :])
    return basis @ ((g+g.T)/2) @ basis.T


def forecast(n, estimate, calibration):
    """Inputs contain neither a held count nor the source spectrum."""
    p, q, neutral, kinetic, tap = enclose(n, c.PITCHES[2], estimate)
    h = kinetic.mean(axis=0)+neutral
    u = tap.mean(axis=0)
    g, dg = calibration
    model = np.diag(h)+g*np.outer(u, u)
    y, v = eigh(model, driver="evd")
    t = c.DURATION
    initial = c.launch(p)
    final = v @ (np.exp(-1j*t*y)*(v.T @ initial))
    # Interval for the full perturbation. Removing a common energy is allowed.
    de = np.ptp(kinetic, axis=0)/2+BAND
    du = np.ptp(tap, axis=0)/2
    norm = np.linalg.norm(u)
    radius = np.linalg.norm(du)
    contact_error = g*radius*(2*norm+radius)+dg*(norm+radius)**2
    distance = t*(de.max()+contact_error)
    reverse = q < 0
    nominal = np.linalg.norm(final[reverse])**2
    f = gradient(v, y, initial, reverse*final, t)
    # First variation plus nonlinear tap terms and a two-sided Duhamel remainder.
    first = (abs(np.diag(f)) @ de + 2*g*abs(f @ u) @ du + dg*abs(u @ f @ u))
    higher = 2*t*(g*radius**2+dg*radius*(2*norm+radius))
    error = first+higher+2*distance**2+1e-8
    mask = abs(h-h[p == 0]) <= .025
    # The norm of the outside component changes by at most distance.
    outside = (np.linalg.norm(final[~mask])+distance+1e-8)**2
    windows = [[int(a[0]), int(a[-1])] for a in np.split(p[mask], np.flatnonzero(
        np.diff(p[mask]) > 1)+1)]
    return dict(reflection=nominal, radius=error, linear=first, distance=distance,
                windows=windows, leakage=outside)
