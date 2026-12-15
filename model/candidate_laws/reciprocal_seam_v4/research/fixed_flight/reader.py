"""Infer a signed line and forecast arrivals from the recorded counts alone."""

from itertools import product
from math import cos, pi, sin, sqrt

import numpy as np
from scipy.linalg import expm

from .plan import DISTANCE, ERROR, FLIGHT, RADIUS, SIZE, THRESHOLD, TRIALS


def rates(counts, shape):
    x = np.asarray(counts)
    if (x.shape != shape or x.dtype.kind not in "iu"
            or np.min(x) < 0 or np.max(x) > TRIALS):
        raise ValueError("Invalid count record")
    return x/TRIALS


def speed(clicks):
    """The tag counts range in links. One outer spacing spans two links."""
    moment = SIZE**2*float(rates(clicks, ()))
    radius = SIZE**2*ERROR+1e-5
    if moment <= radius or moment-radius >= 8:
        raise ValueError("Unresolved speed or outside the transit domain")
    return [sqrt((moment-radius)/8), min(1., sqrt((moment+radius)/8))]


def pitch(record):
    """Reject missing contrast, mixtures off the circle and ambiguous periodic modes."""
    xy = 2*rates(record, (2,))-1
    angles = 2*pi*np.fft.fftfreq(SIZE)
    predicted = np.column_stack((np.cos(angles), np.sin(angles)))
    keep = np.max(abs(predicted-xy), axis=1) <= 2*ERROR
    if keep.sum() != 1:
        raise ValueError("No unique periodic mode")
    return float(angles[keep][0])


def excess(record):
    blank, loaded = rates(record, (2, 3))
    return 24*(loaded-blank)


def infer(tag, launch, terminal):
    """The denominator is the excess on the middle contacts, never a set gain."""
    g = speed(tag)
    q = pitch(launch)
    d = 1-np.exp(1j*q)
    b, x, y = excess(terminal)
    if b <= RADIUS or abs(d) == 0:
        raise ValueError("No resolved transfer")
    centre = float((d*complex(x, y)).real)
    error = float(abs(d.real)+abs(d.imag))*RADIUS
    ratios = [float((centre+i*error)/(b+j*RADIUS)) for i, j in product((-1, 1), repeat=2)]
    ratio = [min(ratios), max(ratios)]
    z = [a*v for a, v in product(g, ratio)]
    return dict(pitch=q, speed=g, ratio=ratio, price=[min(z), max(z)])


def box(interval):
    a, b = interval
    return (a+b)/2, (b-a)/2


def predict(fit, launch, t, *, linear=False):
    """Linear replaces the chord's length by the phase angle at the same slope."""
    q = pitch(launch)
    d = 1-np.exp(1j*q)
    if linear and q:
        d *= abs(q)/abs(d)
    m, dm = box(fit["price"])
    g, dg = box(fit["speed"])
    e = np.hypot(m, g*abs(d))
    s = t if not e else sin(t*e)/e
    cross = (m*s+1j*cos(t*e))*g*d.conjugate()*s
    b = abs(g*d*s)**2
    radius = t*np.hypot(dm, abs(d)*dg)+RADIUS
    return dict(pitch=q, centre=[b, cross.real, cross.imag], radius=float(radius))


def packet(fit):
    """Use only the two measured intervals on a scalar two-seat circuit."""
    m, dm = box(fit["price"])
    g, dg = box(fit["speed"])
    h = np.diag(np.tile([m, -m], SIZE))
    for j in range(2*SIZE):
        k = (j+1) % (2*SIZE)
        h[j, k] = h[k, j] = g if j % 2 == 0 else -g
    step = expm(-1j*h)
    x = np.eye(2*SIZE)[:, 0]
    rows = []
    for t in FLIGHT:
        x = step @ x
        rows.append(dict(t=t, centre=(abs(x)**2).tolist(),
                         radius=RADIUS+t*sqrt(dm*dm+4*dg*dg)))
    return rows


def arrivals(rows):
    """Retain uncertain stops rather than classifying them by their centre."""
    uncertain = []
    for row in rows:
        t, value, radius = row["t"], row["centre"][DISTANCE], row["radius"]
        if value-radius > THRESHOLD:
            return dict(first=None if uncertain else t, by=t, uncertain=uncertain)
        if value+radius >= THRESHOLD:
            uncertain.append(t)
    return dict(first=None, by=None, uncertain=uncertain)
