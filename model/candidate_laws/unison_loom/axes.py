"""Construct first-write contrast settings on a Loom hexagon. See AXES.md."""
from typing import NamedTuple

import numpy as np

from ..chime.ports import M
from .reader import layout


PORTS = (0, 1, 5)


class Setting(NamedTuple):
    corner: int
    word: tuple
    edges: np.ndarray
    backwards: np.ndarray
    z: np.ndarray       # native low-to-high contrasts, indexed by edges


def _sigma(v):
    x, y, z = v
    return np.array([[z, x-1j*y], [x+1j*y, -z]])


def unitary(x):
    """Accept SU(2) or a unit quaternion (w,v) representing w I - i v.sigma."""
    x = np.asarray(x)
    if x.shape == (4,) and np.isrealobj(x):
        x = x[0]*np.eye(2) - 1j*_sigma(x[1:])
    if (x.shape != (2, 2) or not np.isfinite(x).all()
            or abs(np.linalg.det(x)-1) > 1e-12
            or np.linalg.norm(x.conj().T @ x - np.eye(2)) > 1e-12):
        raise ValueError("expected SU(2) or a real unit quaternion")
    return x


def turn(axis, angle):
    return np.cos(angle/2)*np.eye(2) - 1j*np.sin(angle/2)*_sigma(axis)


def rotate(u, v):
    h = u @ _sigma(v) @ u.conj().T
    return np.array([h[1, 0].real, h[1, 0].imag, h[0, 0].real])


def inverse(order, target):
    """Angles in traversal order for U_C U_B U_A, including the spinor sign."""
    if tuple(sorted(order)) != PORTS:
        raise ValueError("expected a permutation of 0, 1, 5")
    a, b, c = M[list(order)]
    x = unitary(target)
    u = rotate(x, a)
    if c @ u < -3/5-1e-13:
        raise ValueError("target outside this order's image")
    # c.R_b(beta)a = 1/5 + (4/5) cos(beta - delta).
    # Use the chord to resolve angles close to the upper endpoint.
    delta = np.arctan2(c @ np.cross(b, a), c @ a - 1/5)
    sine = np.linalg.norm(u-c)/(2*np.sqrt(4/5))
    beta = delta + 2*np.arcsin(min(1., sine))
    beta = (beta+np.pi) % (2*np.pi) - np.pi
    v = rotate(turn(b, beta), a)
    p, q = np.cross(c, v), np.cross(c, u)
    gamma = 0. if np.linalg.norm(q) < 1e-13 else np.arctan2(c @ np.cross(p, q), p @ q)
    rest = (turn(c, gamma) @ turn(b, beta)).conj().T @ x
    alpha = 2*np.arctan2(-np.trace(_sigma(a) @ rest).imag, np.trace(rest).real)
    return np.array([alpha, beta, gamma])


def choose(target, last):
    """Select a regular three-port chart with the requested last port."""
    if last not in PORTS:
        raise ValueError("unavailable last port")
    u = unitary(target)
    def margin(port):
        t = M[last] @ rotate(u, M[port])
        return min(t+3/5, 1-t)
    a, b = sorted((p for p in PORTS if p != last), key=margin, reverse=True)
    order = (a, b, last)
    return order, inverse(order, u)


def solve(info, x, n, last=5):
    """Find a hexagon and first-write z values giving halves X and N†."""
    first, left = choose(x, last)
    second, right = choose(unitary(n).conj().T, last)
    word = first + second
    mesh = layout(info)
    for corners, ids, reverse in mesh.rings:
        if ids.shape[1] != 6:
            continue
        for corner, edges, back in zip(corners, ids, reverse, strict=True):
            if tuple(mesh.port[edges]) == word:
                z = np.where(back, -1., 1.) * np.r_[left, right]
                return Setting(int(corner), word, edges, back, z)
    raise ValueError("required hexagon absent")


def support_bound(z, radius):
    """Lower probability for both quaternion chord errors < radius on this ring."""
    z = np.asarray(z)
    if z.shape != (6,) or not np.isfinite(z).all() or not 0 < radius <= 2:
        raise ValueError("expected six contrast centres and chord radius in (0,2]")
    t = 2*radius/3
    return (2*t/np.sqrt(2*np.pi))**6 * np.exp(-.5*np.sum((np.abs(z)+t)**2))
