"""Evaluation of phases in the packet and contact bounds."""

from math import factorial


def cis(x):
    """Small-argument Taylor evaluation on real |x| ≤ pi. No FFT library needed."""
    y = x * x

    def series(k):
        v = 0.0
        for j in range(16, -1, -1):
            v = ((-1) ** j / factorial(2 * j + k)) + y * v
        return v

    return series(0) + 1j * x * series(1)
