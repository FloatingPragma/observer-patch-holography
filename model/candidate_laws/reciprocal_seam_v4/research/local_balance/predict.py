"""Make signed site forecasts from the lowest local interval and neutral calibration."""

from math import hypot, sqrt

import numpy as np

from ..turning_scale import frame as f
from ..two_lane import reader


def sites(bank, line, delay, price, exchange):
    if price[0] <= 0 or exchange[0] <= 0:
        raise ValueError("Unresolved frequency")
    h = reader.midpoint(exchange)/2
    m = reader.midpoint(price)
    v = f.port(bank, line)
    s = (-1)**bank
    columns = []
    for k in f.GRID:
        r = 1-np.cos(k*np.pi/2)
        u = np.sin(k*np.pi/2)
        d = np.linalg.norm(np.r_[sum(r), u])
        e = hypot(m, h*d)
        # Mv = s v. Project onto the sign s without diagonalizing a guide.
        motion = sum(r)*f.B+np.einsum("i,ijk->jk", u, f.AXES)
        a = ((1+m/e)*v+s*h*(motion @ v)/e)/2
        columns.append(np.exp(-1j*delay*s*e)*a)
    q = np.reshape(columns, (4, 4, 4, 4))
    y = np.fft.ifftn(q, axes=(0, 1, 2), norm="ortho")
    probability = np.sum(abs(y.reshape(64, 4))**2, axis=1)/np.linalg.norm(q)**2
    delta = hypot(reader.half(price), 3*reader.half(exchange))
    error = 2*delta*(delay+2*sqrt(2)/price[0])
    return s*probability, error
