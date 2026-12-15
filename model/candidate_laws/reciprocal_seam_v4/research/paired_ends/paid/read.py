"""Infer a positive energy from receiver counts without the path spectrum."""

from cmath import phase
from math import acos, asin, log, pi, sin, sqrt

import numpy as np

from .detector import TRIALS

BUDGET = 65536
# Covers the omitted spatial correction at three kicks for three windows.
PAD = 4e-8


class Unresolved(ValueError):
    """The counts do not resolve a required branch."""


def frequency(records):
    a = np.asarray(records)
    if a.dtype.kind not in "iu" or a.ndim == 0 or a.shape[-1] != 2:
        raise ValueError("Malformed detector counts")
    n, y = a[..., 0], a[..., 1]
    if np.any(n > TRIALS) or np.any(y < 0) or np.any(y > n):
        raise ValueError("Inconsistent totals")
    if np.any(n == 0):
        raise Unresolved("No admitted trials")
    return y/n, np.sqrt(log(2*BUDGET/.01)/(2*n))+PAD


def intersects(*spans):
    return max(a for a, _ in spans) <= min(b for _, b in spans)


def clock(records, side):
    y, e = frequency(records)
    if y.shape != (2, 2, 4):
        raise ValueError("Missing interferometer comparison")
    x = side*(y[:, 1]-y[:, 0])
    z, w = x[:, 0]-x[:, 1]+1j*(x[:, 2]-x[:, 3])
    dz, dw = np.linalg.norm(e.sum(axis=1).reshape(2, 2, 2).sum(axis=2), axis=1)
    det = z*z-w
    err = dz*(2*abs(z)+dz)+dw
    if abs(det) <= err:
        raise Unresolved("No resolved interference")
    centre = side*phase(det)/2
    radius = asin(err/abs(det))/2
    if centre <= radius or centre+radius >= pi/2:
        raise Unresolved("Ambiguous clock branch")
    return (centre-radius, centre+radius)


def neutral(record, wait):
    hit, e = frequency(record)
    if not e < hit < 1-e:
        raise Unresolved("Neutral transfer unresolved")
    return tuple(wait*sin(1/wait)*asin(sqrt(hit+j*e))/2 for j in (-1, 1))


def inertia(records, side, speed):
    y, e = frequency(records)
    if y.shape != (2, 2):
        raise ValueError("Missing recoil comparison")
    a, b = 1-side*(y[:, 1]-y[:, 0])
    da, db = e.sum(axis=1)
    if a <= da or b <= db or b+db >= 4*(a-da):
        raise Unresolved("Unresolved kinetic branch")
    z = [acos(sqrt((b-j*db)/(4*(a+j*da)))) for j in (-1, 1)]
    if z[0] <= speed[1]:
        raise Unresolved("No positive kinetic mass")
    return tuple(sqrt(k*k-v*v) for k, v in zip(z, reversed(speed), strict=True))


def supply(record):
    hit, e = frequency(record)
    if not .5+e < hit < 1-e:
        raise Unresolved("Unresolved neutral debit")
    return tuple(asin(2*(hit+j*e)-1) for j in (-1, 1))


def charge(cut):
    p, e = frequency(cut)
    if np.any((p <= e) | (p >= 1-e)):
        raise Unresolved("Unresolved flux")
    return tuple(27*(asin(2*(p[0]+j*e[0])-1)-asin(2*(p[1]-j*e[1])-1))
                 for j in (-1, 1))


def forecast(rest, speed):
    z = [sqrt(x*x+3*y*y) for x, y in zip(rest, speed, strict=True)]
    if not 0 < 3*z[0] <= 3*z[1] < pi:
        raise Unresolved("Prediction outside first lobe")
    return [[weight*(v*sin(3*k)/k)**2 for v, k in zip(speed, reversed(z), strict=True)]
            for weight in (2., 2.5, 2.5)]


def infer(records, *, travelling=None):
    n, s = records["n"], records["side"]
    if type(n) is not int or not 8 <= n <= 202 or type(s) is not int or s not in (-1, 1):
        raise ValueError("Unknown observation schedule")
    speed = neutral(records["turn"], 2**n) if travelling is None else travelling
    rest = clock(records["arms"], s)
    moving = inertia(records["direct"], s, speed)
    paid = supply(records["supply"])
    bounds = forecast(rest, speed)
    hits, e = frequency(records["spin"])
    observed = s*(hits[1]-hits[0])
    forecasts = [intersects(band, (x-dx, x+dx))
                 for band, x, dx in zip(bounds, observed, e.sum(axis=0), strict=True)]
    return dict(n=n, side=s, charge=charge(records["cut"]),
                price=[x/2**n for x in rest], phase=rest, kinetic=moving, debit=paid,
                consistent=intersects(rest, moving, paid),
                predicted=bounds, measured=observed, passed=forecasts)
