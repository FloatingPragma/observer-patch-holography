"""Simulate the complete delay filter and meter the two kinds of contact separately."""

from math import sqrt

import numpy as np

from ...dynamics import RATE
from . import graph
from .instruments import N, PASSES

PARK = RATE*(2-sqrt(2))


def filter_step(energy):
    """Ten balanced path comparisons implement the 1024-delay mean."""
    step = np.ones_like(energy, dtype=complex)
    for j in range(10):
        step *= (1+np.exp(-1j*(1 << j)*(energy-PARK)))/2
    if 1 << 10 != N:
        raise ValueError("Check the delay path count")
    return step


def signs(x, turn):
    """Probability of the upper outcome on the mixer and on the single links."""
    a, b = x[::2], x[1::2]
    next_a = np.roll(a, -1)
    next_a[-1] *= turn.conjugate()
    return np.array([np.linalg.norm(a-b)**2, np.linalg.norm(b-next_a)**2])/2


class Exposure:
    """Resolve the supplied wave by actual routes and diagonalize each hand ring."""

    def __init__(self, gates, y, twist=1j):
        self.parts = []
        self.keep = np.zeros(PASSES+1)
        self.bill = np.zeros(PASSES+1)
        self.odd = np.zeros(2)
        for w, turn, output in graph.branches(gates, y, twist):
            e, u = np.linalg.eigh(graph.ring(turn))
            f = filter_step(e)
            mass = w*abs(u[0])**2
            for j in range(PASSES+1):
                distribution = mass*abs(f)**(2*j)
                self.keep[j] += distribution.sum()
                self.bill[j] += distribution @ e
            kept = f**PASSES*u[0].conj()
            self.odd += w*signs(u @ kept, turn)
            self.parts.append((e, w*abs(kept)**2, abs(u[0])**2*f**PASSES, output))
        if abs(self.keep[0]-1) > 1e-12 or abs(self.bill[0]-3*RATE) > 1e-12:
            raise ValueError("Incomplete charged launch")
        self.odd /= self.keep[-1]
        self.work = 2*RATE*(sqrt(2)*self.odd[0]+self.odd[1])
        if abs(self.work+PARK-self.bill[-1]/self.keep[-1]) > 1e-11:
            raise ValueError("The controller did not balance")

    def fringe(self, t):
        """Overlap of the exposed stock with a copy held at the parking price."""
        return sum(p @ np.exp(-1j*t*(e-PARK)) for e, p, _, _ in self.parts)/self.keep[-1]

    def arrival(self, t):
        """Hand and address zero, all A seats, with the other arm untouched."""
        return sum((weights @ np.exp(-1j*t*(e-PARK)))*a[:24]
                   for e, _, weights, a in self.parts)

    def rejected(self):
        return [dict(prob=float(p), energy=float(w/p))
                for p, w in zip(-np.diff(self.keep), -np.diff(self.bill), strict=True)]


def local(waves, t):
    """Recombine the waves before counting. Normalize once across the whole ring."""
    if len(waves) != graph.SIZE:
        raise ValueError("Need every launch phase")
    amplitude = np.fft.ifft([w.arrival(t) for w in waves], axis=0)
    return np.sum(abs(amplitude)**2, axis=(1, 2))/np.mean([w.keep[-1] for w in waves])
