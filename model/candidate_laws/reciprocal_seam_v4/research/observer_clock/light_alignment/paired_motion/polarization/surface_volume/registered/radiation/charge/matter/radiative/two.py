"""The active transverse field on two planes, with the harmonic sums clamped."""

from dataclasses import dataclass
from functools import lru_cache
from itertools import product
from math import comb, factorial, sqrt

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

from .. import plane, ring
from . import bands


def modes():
    # Two horizontal modes at pi, opposite-owner vertical modes at zero and pi.
    v = np.array([8/3, 8/3, 4., 20/3])
    return 4*np.arcsin(np.sqrt(v)/4), 1/np.sqrt(v*(1-v/16))


def paths():
    directions = np.array([[1., 0, 0, 0], [.5, sqrt(.75), 0, 0],
                           [.5, -sqrt(.75), 0, 0], [0, 0, .5, sqrt(.15)]])
    return np.array([directions, directions*[-1, -1, 1, -1]])


@lru_cache(maxsize=None)
def numbers(limit):
    return np.array([row for row in product(range(limit+1), repeat=4) if sum(row) <= limit])


def one_mode(a, limit):
    """Elements of the full Weyl shift, including loss to the omitted tail."""
    raising = np.zeros((limit+1, limit+1))
    for i in range(limit+1):
        for j in range(i+1):
            raising[i, j] = a**(i-j)*sqrt(factorial(i)/factorial(j))/factorial(i-j)
    lowering = raising.T * (-1.)**(np.arange(limit+1)[:, None]+np.arange(limit+1))
    return np.exp(-a*a/2)*(raising @ lowering)


def shift(vector, limit):
    rows = numbers(limit)
    result = np.ones((len(rows), len(rows)))
    for a, slot in zip(vector, rows.T, strict=True):
        result *= one_mode(a, limit)[np.ix_(slot, slot)]
    return result


@lru_cache(maxsize=None)
def material(q):
    count = 4+q
    if q not in (-1, 0, 1):
        raise ValueError("Choose one charge or the neutral reference")
    slots = [ring.add(8, count-1, i) for i in range(8)]
    labels = np.array(ring.basis(8, count))
    occupation = (labels[:, None] >> np.arange(8)) & 1
    bias = occupation @ np.tile([1, 1, -1, -1], 2)
    excess = occupation[:, :4].sum(axis=1)-2
    field = (7/80)*(2*excess-q)**2
    hops = []
    for site in range(2):
        for j, matrix in enumerate(bands.HOP):
            destination = site ^ int(j == 3)
            block = sum(matrix[a, b]*(slots[4*destination+a] @ slots[4*site+b].T)
                        for a, b in zip(*matrix.nonzero(), strict=True))
            hops.append(block.toarray())
    return bias*(1+plane.C), field, hops


@dataclass
class Operator:
    q: int
    limit: int
    diagonal: np.ndarray
    jumps: list
    photon: np.ndarray

    @property
    def size(self):
        return len(self.diagonal)

    def matrix(self, derivative=0):
        """Uniform per-link phase derivative, orders zero through two."""
        if derivative not in (0, 1, 2):
            raise ValueError("Check derivative")
        result = sparse.diags(self.diagonal if not derivative else np.zeros(self.size),
                              dtype=complex, format="csr")
        for a, b, depth in self.jumps:
            if derivative and not depth:
                continue
            term = sparse.kron(sparse.csr_matrix(shift(b, self.limit)),
                               sparse.csr_matrix(a*(1j**derivative)), format="csr")
            result += term+term.conj().T
        return result

    def square(self):
        """Compute P H² P by composing full displacements before compression."""
        free = np.diag(self.diagonal**2).astype(complex)
        directed = [(h, a) for h, a, _ in self.jumps]
        directed += [(h.conj().T, -a) for h, a, _ in self.jumps]
        combined = {}
        for h, a in directed:
            term = np.kron(shift(a, self.limit), h)
            free += term*(self.diagonal[None, :]+self.diagonal[:, None])
            for w, b in directed:
                key = tuple(a+b)
                combined[key] = combined.get(key, 0)+h @ w
        for key, matrix in combined.items():
            free += np.kron(shift(key, self.limit), matrix)
        return free


def operator(q, limit, divisor=1, active=(True, True)):
    if limit < 0 or divisor <= 0 or len(active) != 2:
        raise ValueError("Check photon count, price and the two wave families")
    frequency, eta = modes()
    site, electrostatic, hops = material(q)
    price = plane.KAPPA/divisor
    increments = paths()*np.sqrt(price*eta)*np.repeat(active, 2)
    jumps = [(h, change, j % 4 == 3)
             for j, (h, change) in enumerate(zip(hops, increments.reshape(8, 4), strict=True))]
    wave = numbers(limit) @ frequency
    diagonal = (wave[:, None]+site+price*electrostatic).ravel()
    return Operator(q, limit, diagonal, jumps, wave)


def ground(op):
    h = op.matrix()
    if op.size <= 100:
        return np.linalg.eigh(h.toarray())
    initial = np.random.default_rng([2026120202, op.q+1, op.limit])
    vector = initial.normal(size=op.size)+1j*initial.normal(size=op.size)
    values, states = eigsh(h, k=5, which="SA", v0=vector, tol=2e-12)
    order = np.argsort(values)
    rank = 1 if not op.q else 2
    trial = np.linalg.qr(states[:, order[:rank]])[0]
    energy = values[order][0]
    if np.max(abs(values[order][:rank]-energy)) > 1e-8:
        raise ArithmeticError("Check the charged doublet")
    if np.linalg.norm(h @ trial-energy*trial) > 1e-8:
        raise ArithmeticError("Check the retained eigenspace")
    return values[order], trial


def report(q, limit, divisor=1, active=(True, True)):
    op = operator(q, limit, divisor, active)
    energy, states = ground(op)
    rank = 1+abs(q)
    state = states[:, 0]
    density = np.abs(state.reshape(-1, comb(8, 4+q)))**2
    electric = density.sum(axis=0) @ material(q)[1]*plane.KAPPA/divisor
    radiation = density.sum(axis=1) @ op.photon
    return dict(ground=energy[0], separation=energy[rank]-energy[0],
                electric=electric, radiation=radiation,
                material=energy[0]-electric-radiation, vacuum=density[0].sum())


if __name__ == "__main__":
    for limit in (0, 1, 2, 3, 4):
        neutral = report(0, limit)
        added = report(1, limit)
        print(limit, added["ground"]-neutral["ground"], neutral, added, flush=True)
