"""Predict the first shared covariance correction using a free electric pulse."""

from functools import cache
from math import pi, sin

import numpy as np

from ..joint_price import bath
from ..pair_source import loops, pulse

WIDTH = 1024
POWER = 10
STOPS = POWER*(WIDTH-1)
GRID = 2**15
RATES = (bath.G, bath.G/2, 3*bath.G/4)


def coefficient(data, rate):
    """Second-order difference in connected tip frequencies from stationary modes."""
    d = 2*rate
    return float(-d/8*np.sum(data.theta*data.alpha[:, 1]*data.alpha[:, 2]/(d+data.theta)**2))


@cache
def kernel():
    weight = np.ones(1)
    for _ in range(POWER):
        weight = np.convolve(weight, np.ones(WIDTH)/WIDTH)
    coefficients = np.correlate(weight, weight, mode="full")[STOPS:]
    return coefficients/coefficients[0]


def filter_row(rate):
    """A positive circular kernel averaged on a discrete frequency grid."""
    d = 2*rate
    if not bath.G <= d <= 2*bath.G:
        raise ValueError("Outside derivative bound")
    theta = 2*pi*abs(np.fft.fftfreq(GRID))
    keep = (theta >= .025) & (theta <= 1.3)
    y = np.zeros_like(theta)
    y[keep] = 1/(np.sinc(theta[keep]/pi)*(d+theta[keep])**2)
    k = kernel()
    scale = bath.CHI*bath.J**2*d/8
    # Positive lags have a conjugate partner. Each cosine uses two electric visits.
    row = -scale*np.fft.rfft(y, norm="forward").real[:len(k)]*k
    taps = row.copy()
    taps[:-1] += row[1:]
    tail = (STOPS+1)/(WIDTH*sin(.01))**(2*POWER)
    error = scale*(41*(1-k[1])+16*tail)
    return taps, float(error)


def trace():
    """Issue a lower write. Keep the two charges held for every following visit."""
    chart, _, _ = loops.geometry()
    curl, area = pulse.faces(chart)
    left, right = [chart.index[tuple(sorted(pair))] for pair in bath.LINKS]
    # The outgoing lower is negative in the common link orientation, the dual positive.
    if not all(a > b for a, b in bath.LINKS):
        raise ValueError("Check probe orientation")
    field = np.zeros(len(chart.seams))
    field[left] = -1.
    flux = np.zeros(len(area))
    readings = np.empty(STOPS+1)
    readings[0] = field[right]
    inward = (bath.H*curl.T).tocsr()
    outward = (bath.H*curl).tocsr()
    for stop in range(1, STOPS+1):
        flux -= inward @ field
        field += outward @ (flux/area)
        readings[stop] = field[right]
    return readings


def forecast(values, rate):
    row, error = filter_row(rate)
    return dict(estimate=float(row @ values), bias=error, gain=float(abs(row).sum()))
