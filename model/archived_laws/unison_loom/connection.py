"""Oriented seam memory. All electric components use the lower home's frame."""
from collections import defaultdict

import numpy as np

from ..chime import ports
from ..unison import candidate
from ..unison_weave.transport import face
from . import archive_math

H = S = 1/3
Y = 1j*np.diag([1/3]*3 + [-1/2]*2)


def turns(port, delta):
    """Port rotations from the opening contrast, shared by law and readers."""
    worker = archive_math.current.get()
    if worker is not None:
        return worker.turns(port, delta)
    z = np.sqrt(S)*delta/2
    c = np.expm1(1j*z)[:, None, None]
    return np.eye(5) + c*ports.P[port] + c.conj()*ports.Q[port]


def adj(x):
    return x.conj().swapaxes(-2, -1)


def drift(e):
    """exp(h E), preserving the block split even at degenerate eigenvalues."""
    out = np.zeros_like(e)
    for block in (slice(3), slice(3, 5)):
        d, v = np.linalg.eigh(-1j*e[:, block, block])
        out[:, block, block] = (v*np.exp(1j*H*d)[:, None, :]) @ adj(v)
    return out


def channels(loops):
    diag = loops.diagonal(axis1=-2, axis2=-1)
    a, b = diag[..., :3].sum(-1), diag[..., 3:].sum(-1)
    return np.stack([a.real, a.imag, b.real, b.imag], axis=-1)


def central(e):
    return e[:, :3, :3].trace(axis1=1, axis2=2).imag


class Mesh:
    def __init__(self, info):
        self.chart = {key: info[key] for key in ("faces", "neighbors", "ballots")}
        _, pairs, idx, _, area = candidate.appointments(info)
        self.ends = np.asarray(pairs)[np.argsort(idx)]
        lookup = {tuple(pair): k for k, pair in enumerate(self.ends)}
        self.size = len(area)
        grouped = defaultdict(list)
        for i in range(self.size):
            route = face(info, i)
            grouped[len(route)].append((i, [lookup[min(a,b), max(a,b)] for a,b in route],
                                        [a > b for a,b in route]))
        self.rings = [tuple(map(np.array, zip(*rows))) for rows in grouped.values()]

    def evaluate(self, u, derivative=True):
        worker = archive_math.current.get()
        if worker is not None:
            loops, gradient = worker.evaluate(self, u)
            return loops, gradient if derivative else np.zeros_like(gradient)
        loops = np.empty((self.size, 5, 5), complex)
        total = np.zeros_like(u)
        for corners, ids, reverse in self.rings:
            v = u[ids]
            v[reverse] = adj(v[reverse])
            m = v.shape[1]
            w = v[:, 0]
            for k in range(1, m):
                w = v[:, k] @ w
            loops[corners] = w
            if derivative:
                for k in range(m):
                    # Express each ring in the seam's input frame. A reverse
                    # traversal contributes the negative at the next vertex.
                    nxt = v[:, k] @ w @ adj(v[:, k])
                    t = np.where(reverse[:, k, None, None], -nxt, w)
                    np.add.at(total, ids[:, k], (6/m)*t)
                    w = nxt
        g = (total - adj(total))/2
        g -= np.eye(5)*g.trace(axis1=1, axis2=2)[:, None, None]/5
        return loops, g

    def force(self, u):
        """Right gradient of V. The electric kick has the opposite sign."""
        return self.evaluate(u)[1]

    def loops(self, u):
        return self.evaluate(u, False)[0]

    def step(self, u, e, flux, gradient=None):
        if gradient is None:
            gradient = self.force(u)
        worker = archive_math.current.get()
        if worker is not None:
            return worker.step(self, u, e, flux, gradient)
        new = e + flux[:, None, None]*Y - H*gradient
        return u @ drift(new), new
