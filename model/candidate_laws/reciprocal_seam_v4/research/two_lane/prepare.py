"""Reversible filling from local occupations and vacant paths. No spectral input."""

from math import comb, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import RATE
from . import guide

ORDER = 32


def taps(n):
    """Odd sine coefficients of the truncated inverse square root filter."""
    return np.array([(2*n+1)*comb(2*n, n)*comb(2*n+1, n-j)/(16**n*(2*j+1))
                     for j in range(n+1)])


class ReflectedFill:
    """Prepare from an orthonormal basis of the positive reversal ports."""

    def __init__(self, free, sign, occupied, n):
        self.free, self.sign = free, sign
        eye = np.eye(len(free))
        if (occupied.shape != (len(free), len(free)//2)
                or np.linalg.norm(2*occupied @ occupied.conj().T-eye-sign) > 1e-12
                or np.linalg.norm(sign @ sign-eye) > 1e-12):
            raise ValueError("Invalid reversal ports")
        if np.linalg.norm(self.free @ self.sign+self.sign @ self.free) > 1e-12:
            raise ValueError("An uncompensated field spoils the reversal")
        u = expm(-1j*self.free)
        eye = np.eye(len(u))
        paths = [eye]
        coefficients = [1.]
        for j, a in enumerate(taps(n)):
            x = np.linalg.matrix_power(u, 2*j+1)
            paths.extend([1j*self.sign @ x, -1j*x @ self.sign])
            coefficients.extend([a/2, a/2])
        weights = np.array(coefficients)/(sqrt(2)*(1+sqrt(5)))
        tail = (1-weights.sum())/2
        if tail < 0:
            raise ValueError("No normalized path splitter")
        self.paths = np.array(paths+[eye, -eye])
        self.origin = np.eye(len(self.paths))[0]
        v = np.sqrt(np.r_[weights, tail, tail])-self.origin
        self.mix = np.eye(len(v))-2*np.outer(v, v)/(v @ v)
        self.initial = self.origin[:, None, None]*occupied

    def split(self, x):
        return (self.mix @ x.reshape(len(self.mix), -1)).reshape(x.shape)

    def block(self, x, inverse):
        routes = self.paths.conj().transpose(0, 2, 1) if inverse else self.paths
        return self.split(routes @ self.split(x))

    def reflect(self, x):
        y = -x
        y[0] = x[0]
        return y

    def send(self, x, inverse=False):
        y = self.block(x, inverse)
        for _ in range(2):
            z = self.block(self.reflect(y), not inverse)
            y = -self.block(self.reflect(z), inverse)
        return y

    def run(self):
        y = self.send(self.initial)
        x = self.send(y, inverse=True)
        a = y[0]
        flat = y.reshape(-1, a.shape[1])
        reverse = float(np.linalg.norm(x-self.initial))
        orthogonal = float(np.linalg.norm(flat.conj().T @ flat-np.eye(len(a)//2)))
        if max(reverse, orthogonal) > 1e-10:
            raise ValueError("Incomplete reversal or occupied columns")
        return a @ a.conj().T, dict(paths=len(y), stocks=a.shape[1], reverse=reverse,
                                    orthogonal=orthogonal, leak=float(np.linalg.norm(y[1:])**2),
                                    work=float(np.vdot(a, self.free @ a).real))


class Fill(ReflectedFill):
    def __init__(self, h, n=ORDER):
        eye = np.eye(len(h))
        super().__init__(h-3*RATE*eye, guide.GAMMA, eye[:, np.diag(guide.GAMMA) > 0], n)
