"""One track with two stores. A load instrument acts on common modes of seven copies."""

from math import pi, sqrt
from operator import index

import numpy as np
from scipy.linalg import expm

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..filled_arms.meter import infer
from .wiring import PLACES, RIM, fields

EYE = np.eye(len(PLACES))
GRAD = np.array([EYE[i] - EYE[j] for i, j in RIM])


def wave(seat, pitch=3):
    """Amplitude on one parity of the six cells. Pitch three has alternating signs."""
    if seat not in (0, 1) or not 0 <= index(pitch) < 6:
        raise ValueError("Select one sublattice and one of six pitches")
    v = np.zeros(len(PLACES), complex)
    phase = (-1.)**np.arange(6) if pitch == 3 else np.exp(2j*pi*pitch*np.arange(6)/6)
    v[seat:12:2] = phase/sqrt(6)
    return v


class Ring:
    def __init__(self, parity=1, gain=RATE, price=1, layout="paired"):
        self.flux = np.asarray([list(f) for f in fields(parity, layout)], dtype=float)
        self.electric = price*self.flux**2/PHASE_DENOMINATOR
        self.idle = np.diag(self.electric.sum(axis=1))
        self.kinetic = gain*GRAD.T @ GRAD
        self.h = self.idle + self.kinetic
        self.gain = gain

    def work(self, columns):
        """One reading per cable and contact, summed over occupied inputs."""
        v = np.column_stack(columns)
        if not np.allclose(v.conj().T @ v, np.eye(len(columns)), atol=1e-12, rtol=0):
            raise ValueError("Occupy orthogonal inputs")
        loads = (abs(v)**2).sum(axis=1)
        fields_paid = loads @ self.electric
        odd = (abs(GRAD @ v)**2).sum(axis=1)/2
        return float(fields_paid.sum()), float(2*self.gain*odd.sum())

    def motion(self):
        """One lower on each odd root and one parked. Read two even wave ports."""
        rates = []
        for t in (1, 2):
            out = expm(-1j*t*self.h) @ EYE[[1, 3, 5, 7, 9, 11, 12]].T
            rates.append([np.linalg.norm(wave(0, pitch).conj() @ out)**2 for pitch in (2, 1)])
        return np.array(rates).T

    def controls(self):
        """Use only the moving banks to programme the five occupied spectators."""
        result = infer(self.motion())
        return sum(result["pair"])/4, sum(result["slope"])/2

    def spectators(self, upper):
        """Five moving negative lines. The stationary input of lower price is separate."""
        d, g = self.controls()
        if upper == 1:
            d = -d
        columns = []
        for pitch in (0, 1, 2, 4, 5):
            z = -g*(1+np.exp(-2j*pi*pitch/6))
            _, v = np.linalg.eigh([[d, z], [z.conjugate(), -d]])
            columns.append(np.column_stack([wave(i, pitch) for i in (0, 1)]) @ v[:, 0])
        return columns

    def weigh(self, upper, store=12):
        """Change one ring load while keeping the total charge of all seven copies."""
        if store not in (12, 13):
            raise ValueError("Use one of the two stores")
        common = self.spectators(upper)
        high, low = wave(upper), wave(1-upper)
        a, b = EYE[store], EYE[25-store]
        ref = common + [low, a]
        loaded = common + [low, high]
        hole = common + [a, b]
        receipts = np.array([self.work(v) for v in (ref, loaded, hole)])
        # Prepare single sharp transfers on fresh copies. Include both parities.
        ordinary = np.mean([self.work([EYE[j]]) for j in range(12)], axis=0)
        transfer = np.array([ordinary-self.work([a]), self.work([b])-ordinary])
        charged = receipts[1:]-receipts[0]
        return dict(banks=receipts.tolist(), reference=transfer.tolist(),
                    raw=charged.sum(axis=1).tolist(),
                    signed_cost=(charged-transfer).sum(axis=1).tolist())


def residual(h, columns):
    """Norm of the generator leaking out of an occupied subspace."""
    v = np.column_stack(columns)
    return np.linalg.norm(h @ v - v @ (v.conj().T @ h @ v))
