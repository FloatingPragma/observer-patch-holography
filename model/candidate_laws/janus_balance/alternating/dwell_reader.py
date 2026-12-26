"""Measure an echo using four terminal ports per pair and a frozen calibration."""

from functools import cache
from math import log

import numpy as np

from . import wait_reader

P = wait_reader.real(wait_reader.waiting.RATE)
T = 6/5


def dual(model, values):
    shifted = values-values[0]
    return values[0]+model.T @ np.linalg.solve(model @ model.T, shifted)


@cache
def scores():
    sender = wait_reader.columns(4)[0]
    relay = sender[:3]

    def read(model, direction, size):
        n = np.arange(size)
        mean = dual(model, n/P)
        second = dual(model, n*(n-1+P)/P**2)
        exponential = dual(model, (1+(direction-1)/P)**n)
        return mean, second, exponential

    a, square, x = (w[:, None] for w in read(sender, T, 5))
    b, other, y = read(relay, 1/T, 3)
    raw = a+np.zeros_like(b)
    return np.array([raw, a-b, x*y, square+other-2*a*b-4*(a-b)+4])


def predictions(early):
    if early:
        return np.array([3+P, 2, T*T, 0])
    return np.array([3+P, 3+P, T**3*(1-P+P*T), 1+3*P])


def summarize(counts, arm):
    """No page indices or actual dwell decisions enter."""
    histogram = np.zeros((144, 144), dtype=int)
    for (sign, a, b), size in counts.items():
        if sign == arm:
            histogram[a, b] += size
    n = histogram.sum()
    if not n:
        raise ValueError("Missing arm")
    table = scores()
    model = wait_reader.columns(4)[0]
    second = np.max(model @ (table*table) @ model[:3].T, axis=(1, 2))
    width = np.ptp(table, axis=(1, 2))
    term = log(320)/n
    c = width*term/3
    return (n, (table*histogram).sum(axis=(1, 2))/n, predictions(arm > 0),
            c+np.sqrt(c*c+2*second*term))


def summary(counts):
    return [summarize(counts, arm) for arm in (1, -1)]
