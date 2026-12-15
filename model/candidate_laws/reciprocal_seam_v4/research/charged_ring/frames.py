"""Lift the v4 port words to five frames and two equal-charge routes per frame."""

from functools import lru_cache

import numpy as np

from ... import charts

PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


@lru_cache(maxsize=1)
def frames():
    """Each frame consists of three commuting nonidentity involutions."""
    maps = {tuple(p) for p, _, _ in charts.lifts()}
    identity = np.arange(12)
    half = [np.array(p) for p in maps if p != tuple(identity)
            and np.array_equal(np.array(p)[list(p)], identity)]
    groups = {tuple(sorted(tuple(q) for q in half if np.array_equal(p[q], q[p])))
              for p in half}
    if len(half) != 15 or len(groups) != 5 or any(len(k) != 3 for k in groups):
        raise ValueError("Port maps do not define the five frames")
    return tuple(sorted(groups))


@lru_cache(maxsize=60)
def relabel(p):
    p = np.array(p)
    inverse = np.argsort(p)
    images = [tuple(sorted(tuple(p[list(x)][inverse]) for x in k)) for k in frames()]
    return tuple(frames().index(image) for image in images)


def turn(p, u):
    """Use the weak matrix as a two-route interferometer. Both routes carry a lower."""
    return np.kron(np.eye(5)[:, relabel(tuple(p))], u[3:, 3:])


def vertex(i):
    u = charts.vertex(i)
    h = charts.booked_generators()
    distance = np.linalg.norm((u @ h @ u.conj().T)[:, None]-h[None, :], axis=(2, 3))
    if distance.min(axis=1).max() > 1e-12:
        raise ValueError("Unidentified vertex")
    return turn(distance.argmin(axis=1), u)


def selector():
    """Reject the constant frame, then interfere idle with the twelve vertex turns."""
    difference = np.kron(np.eye(5)-np.ones((5, 5))/5, np.eye(2))
    mean = sum(vertex(j) for j in range(12))/12
    return (np.eye(10)-6*mean) @ difference/7


@lru_cache(maxsize=1)
def code():
    """First-frame input, conditioned on both detector flags."""
    accepted = selector()[:, :2]
    probability = float(np.linalg.norm(accepted[:, 0])**2)
    if not np.allclose(accepted.conj().T @ accepted, probability*np.eye(2),
                       atol=1e-13, rtol=0):
        raise ValueError("The filter distinguishes its two inputs")
    out = accepted/np.sqrt(probability)
    out.setflags(write=False)
    return out, probability


def bloch(u):
    images = u @ PAULI @ u.conj().T
    return np.einsum("iab,jba->ij", PAULI, images).real/2


def axis(r):
    a = np.array([r[2, 1]-r[1, 2], r[0, 2]-r[2, 0], r[1, 0]-r[0, 1]]).real
    return a/np.linalg.norm(a)


def triad(x, y):
    z = np.cross(x, y)
    z /= np.linalg.norm(z)
    return np.column_stack([x, np.cross(z, x), z])


def calibration():
    """Align the receiver's three analysers on two nonparallel vertex readings only."""
    address = triad(*(axis(charts.vertex(i)[:3, :3]) for i in (0, 1)))
    v, _ = code()
    spin = triad(*(axis(bloch(v.conj().T @ vertex(i) @ v)) for i in (0, 1)))
    return address @ spin.T


def census():
    v, success = code()
    axes = calibration()
    errors = []
    signs = {}
    for p, _, u in charts.lifts():
        out = turn(p, u) @ v
        m = v.conj().T @ out
        errors.append([np.linalg.norm(out-v @ m),
                       np.linalg.norm(axes @ bloch(m) @ axes.T-u[:3, :3]),
                       np.linalg.norm(np.linalg.det(m)-1)])
        signs.setdefault(tuple(p), []).append(m)
    opposite = max(np.linalg.norm(a+b) for a, b in signs.values())
    return dict(accepted=success, frames=len(frames()), lifts=len(errors),
                errors=np.max(errors, axis=0).tolist(), opposite=float(opposite))
