"""One local and one directed comparison per chart axis, with the same gain."""

from functools import lru_cache
from math import pi, sqrt

import numpy as np
from scipy.linalg import expm
from scipy.sparse import bmat, diags, eye, kron

from ...dynamics import RATE
from ..charged_ring import frames, spin
from .tree import SIDE, SITES

COORDS = np.array(list(np.ndindex((SIDE,)*3)))
REST = (0., 0., 0.)
MOVING = ((pi/2, 0., 0.), (pi/2, pi/2, 0.))


@lru_cache(maxsize=2)
def axes(full=False):
    """Multiply a chart half turn by i and choose the right-handed third lift."""
    a, b, _ = [1j*pair[0] for pair in spin.half_turns()]
    third = -1j*a @ b
    if not any(np.allclose(third, 1j*w, atol=1e-13, rtol=0) for w in spin.half_turns()[2]):
        raise ValueError("The third axis is absent from the chart")
    if full:
        return np.array([a, b, third])
    v, _ = frames.code()
    return v.conj().T @ axes(True) @ v


def shift(j):
    """Output at x receives the input at x+e_j. The wrap is a booked path too."""
    ids = np.arange(SITES).reshape((SIDE,)*3)
    return eye(SITES, format="csr")[np.roll(ids, -1, axis=j).ravel()]


def block(u):
    """The Hermitian exchange of two layers, using u in one direction."""
    return bmat([[None, u], [u.getH(), None]], format="csr")


def comparison(j, phase, full=False, polar=True):
    """Opposite directions use adjoint phase bookings on the same pair of endpoints."""
    a = axes(full)[j]
    ident = np.eye(len(a))
    if not polar:
        a = ident
    t = diags(np.exp(1j*phase)) @ shift(j)
    return (kron(t, (ident+a)/2, format="csr")
            + kron(t.getH(), (ident-a)/2, format="csr"))


class Release:
    def __init__(self, tree, *, full=False, gain=RATE, local=RATE, phase=None, polar=True):
        self.tree = tree
        self.prices = tree.bills()
        self.dim = 10 if full else 2
        if phase is None:
            phase = np.zeros((3, SITES))
        if np.shape(phase) != (3, SITES) or not np.isfinite(phase).all() or not np.isrealobj(phase):
            raise ValueError("Supply a finite real setting on each positive directed link")
        self.paths = [comparison(j, phase[j], full, polar) for j in range(3)]
        self.gain, self.local = gain, local
        size = SITES*self.dim
        cross = 3*local*eye(size, format="csr") + gain*sum(self.paths)
        self.h = diags(np.repeat(self.prices[:-2], self.dim) + 3*(local+gain)) - block(cross)
        if full:
            self.h += kron(eye(2*SITES), spin.energy(), format="csr")

    def work(self, columns):
        """Independent cable and contact readings. Inputs may be several orthogonal modes."""
        v = np.asarray(columns).reshape(2, SITES, self.dim, -1)
        if not np.allclose(columns.conj().T @ columns, np.eye(v.shape[-1]), atol=1e-11, rtol=0):
            raise ValueError("Use orthogonal normalized columns")
        load = (abs(v)**2).sum(axis=(2, 3)).ravel()
        a, b = v.reshape(2, SITES*self.dim, -1)
        contact = np.array([3*self.local*np.linalg.norm(a-b)**2] + [
            self.gain*np.linalg.norm(a-u @ b)**2 for u in self.paths])
        internal = 0.
        if self.dim == 10:
            codes = v.transpose(2, 0, 1, 3).reshape(10, -1)
            internal = sum(RATE*np.linalg.norm(codes+frames.vertex(j) @ codes)**2/2
                           for j in range(12))
        return np.array([load @ self.prices[:-2], *contact, internal])


def port(q, full=False):
    """Four comparison columns in the alternating convention at the detector."""
    phase = np.exp(1j*(COORDS @ (np.array(q)+pi)))/sqrt(SITES)
    return np.kron(np.eye(2), np.kron(phase[:, None], frames.code()[0] if full else np.eye(2)))


def rates(s):
    """Inlet launch, read both tip signs on counts one and two."""
    readings = []
    for q in MOVING:
        w = port(q, s.dim == 10)
        h = w.conj().T @ (s.h @ w)
        if np.linalg.norm(s.h @ w-w @ h) > 1e-11:
            raise ValueError("The moving ports leak")
        u = expm(-1j*h)
        readings.append([float(np.linalg.norm(v[:2, 2])**2) for v in (u, u @ u)])
    return np.array(readings)
