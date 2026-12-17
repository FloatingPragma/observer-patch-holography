"""Lowest energy with a residual in the full charge and oscillator space."""

from dataclasses import dataclass
from functools import cache
from itertools import combinations_with_replacement
from math import comb

import numpy as np
from scipy.sparse import coo_matrix, diags, eye, kron
from scipy.sparse.linalg import eigsh

from . import bath


@dataclass(frozen=True)
class Line:
    booking: bath.Booking
    g: float
    cap: int
    frame: np.ndarray
    lower: np.ndarray
    state: np.ndarray
    energy: float
    second_floor: float
    residual: tuple

    @property
    def loss(self):
        return sum(self.residual)/(self.second_floor-self.energy)

    @property
    def angle(self):
        return np.sqrt(sum(self.residual))/(self.second_floor-self.energy)

    @property
    def overlap(self):
        """Lower bound on squared overlap of the prepared ray with the true line."""
        s = abs(self.state[:, 0].sum())/np.sqrt(len(self.state))
        e = min(1., self.angle)
        return max(0., s*np.sqrt(1-e*e)-e*np.sqrt(max(0., 1-s*s)))**2


def subspace(b, steps):
    """Expand the force directions by the full diagonal frequency operator."""
    h = bath.cost(b)[1]
    cols = b.positions.shape[1]
    block = h @ (2*b.positions-1)
    if steps < 1 or min(np.linalg.svd(block, compute_uv=False)) < 1e-8:
        raise ValueError("Unresolved force span")
    axis = np.empty((len(h), 0))
    for _ in range(steps):
        for _ in range(2):
            block -= axis @ (axis.T @ block)
        q, r = np.linalg.qr(block)
        if min(abs(r.diagonal())) < 1e-12:
            raise ValueError("Krylov block lost rank")
        axis = np.column_stack((axis, q[:, :cols]))
        block = b.theta[:, None]*q
    np.testing.assert_allclose(axis.T @ axis, np.eye(axis.shape[1]), rtol=0, atol=1e-12)
    return axis


@cache
def lowering(modes, cap):
    """One sparse annihilator per mode, ordered by total occupation."""
    words = [w for k in range(cap+1)
             for w in combinations_with_replacement(range(modes), k)]
    index = {word: i for i, word in enumerate(words)}
    triples = [[] for _ in range(modes)]
    for j, word in enumerate(words):
        for mode in sorted(set(word)):
            i = word.index(mode)
            triples[mode].append((index[word[:i]+word[i+1:]], j, np.sqrt(word.count(mode))))
    ops = []
    for row in triples:
        i, j, v = zip(*row, strict=True)
        ops.append(coo_matrix((v, (i, j)), shape=(len(words),)*2).tocsr())
    return ops, comb(modes+cap-1, cap-1)


def matrix(b, g, frame, ops):
    k = len(b.positions)
    n = ops[0].shape[0]
    v, h = bath.cost(b)
    matter = np.diag(v)
    for flip in b.flips:
        matter += g*(np.eye(k)-np.eye(k)[flip])
    omega = frame.T @ (b.theta[:, None]*frame)
    force = frame.T @ h
    number = sum(a.T @ sum(w*c for w, c in zip(row, ops, strict=True))
                 for a, row in zip(ops, omega, strict=True))
    out = kron(matter, eye(n), format="csr")+kron(eye(k), number, format="csr")
    for a, row in zip(ops, force, strict=True):
        out += kron(diags(row), a+a.T, format="csr")
    return out


def solve(b, steps=4, cap=5, g=bath.G):
    frame = subspace(b, steps)
    ops, top = lowering(frame.shape[1], cap)
    op = matrix(b, g, frame, ops)
    start = np.zeros((len(b.positions), ops[0].shape[0]))
    start[:, 0] = 1.
    _, vec = eigsh(op, k=1, which="SA", v0=start.ravel(), tol=1e-13)
    psi = vec[:, 0]/np.linalg.norm(vec[:, 0])
    energy = float(psi @ (op @ psi))
    internal = np.linalg.norm(op @ psi - energy*psi)**2
    floor = bath.threshold(b, g)
    if not energy < floor:
        raise ValueError("Cannot isolate the lowest line")
    state = psi.reshape(start.shape)
    lowered = np.stack([(a @ state.T).T for a in ops], axis=1)
    h = bath.cost(b)[1]
    force = frame.T @ h
    omega = b.theta[:, None]*frame
    leak = omega-frame @ (frame.T @ omega)
    force_leak = h-frame @ force
    exterior = 0.
    ceiling = 0.
    for i, x in enumerate(state):
        # One quantum in the orthogonal field space. Keep the cross term.
        _, r = np.linalg.qr(np.column_stack((leak, force_leak[:, i])))
        exterior += np.linalg.norm(r @ np.vstack((lowered[i], x)))**2
        # One additional quantum in the retained space above the total cutoff.
        c = force[:, i]
        ceiling += (c @ c)*(x[top:] @ x[top:]) + np.linalg.norm(
            sum(v*(a[:, top:] @ x[top:]) for v, a in zip(c, ops, strict=True)))**2
    return Line(b, g, cap, frame, lowered, state, energy, floor, (internal, exterior, ceiling))


def accounts(line):
    b = line.booking
    psi = line.state
    prob = (psi**2).sum(axis=1)
    static = b.static @ prob
    exchange = [line.g*np.sum((psi-psi[f])**2)/2 for f in b.flips]
    # The translated oscillators read a + shift on each location.
    field = 0.
    for i, x in enumerate(psi):
        weighted = np.sqrt(b.theta)[:, None]*np.column_stack((line.frame, b.shift[:, i]))
        _, r = np.linalg.qr(weighted)
        field += np.linalg.norm(r @ np.vstack((line.lower[i], x)))**2
    return float(static), np.array(exchange), float(field)
