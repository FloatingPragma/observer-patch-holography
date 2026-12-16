"""Read the signed charge after one release, even when the store is blocked."""

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

from .... import read
from ... import geometry
from .. import plane, ring

OFFSETS = (-1, 1)
SIGNS = (1, -1)
SETTINGS = tuple((s, j) for s in SIGNS for j in OFFSETS)


def launch(n, q, initial):
    """Fully exchange one normalised orbital with the store. Retain the null branch."""
    count = n if q == 1 else n-1
    rail = 0 if q == 1 else 1
    eye = sparse.eye(len(ring.basis(2*n, n)))
    slots = [ring.add(2*n, count, rail*n+i) for i in range(n)]
    transferred, blocked = [], []
    for sign, start in SETTINGS:
        phase = sign*2*np.pi*(np.arange(n)-start)/n
        coefficients = (1+np.exp(1j*phase))/np.sqrt(2*n)
        change = sum(a*(create if q == 1 else create.T)
                     for a, create in zip(coefficients, slots, strict=True))
        gate = sparse.kron(change, eye, format="csr")
        moved = gate @ initial
        missed = initial-gate.conj().T @ moved
        if abs(np.linalg.norm(moved)**2+np.linalg.norm(missed)**2-1) > 1e-11:
            raise ArithmeticError("The controller did not exhaust the input")
        transferred.append(moved)
        blocked.append(missed)
    return np.column_stack(transferred), np.column_stack(blocked)


def incoming(n, count, spin, source):
    """Sum every directed hop from the chosen neighbour to plane zero."""
    h = ring.current(n, spin, 1)
    return sum(h[i, j]*(ring.add(2*n, count-1, i) @ ring.add(2*n, count-1, j).T)
               for i in (0, n) for j in (source, n+source))


def apparatus(n, q):
    kinetic, work = ring.components(n, (n+q, n), 1)
    edges = [sparse.kronsum(incoming(n, n, -1, j), incoming(n, n+q, 1, j), format="csr")
             for j in (n-1, 1)]
    charge = []
    for count in (n+q, n):
        bits = np.array(ring.basis(2*n, count))
        charge.append((bits & 1)+((bits >> n) & 1)-1)
    at_plane = (charge[0][:, None]+charge[1][None, :]).ravel()
    gauge = sparse.diags(at_plane, dtype=float)
    commutator = gauge @ kinetic-kinetic @ gauge
    residue = commutator-sum(edges)+sum(edges).T
    if np.max(abs(residue.data), initial=0.) > 1e-12:
        raise ArithmeticError("Unaccounted current")
    return kinetic+sparse.diags(plane.KAPPA*work), plane.KAPPA*work, edges, at_plane


def channel(n, q, start):
    h, diagonal, edges, at_plane = apparatus(n, q)
    nodes, weights = np.polynomial.legendre.leggauss(32)
    rates = np.zeros((2, len(SETTINGS)))
    wave = start
    last = 0.
    for t, w in zip((nodes+1)/2, weights, strict=True):
        wave = expm_multiply((-1j*(t-last))*h, wave)
        for j, edge in enumerate(edges):
            rates[j] += w*np.sum(wave.conj()*(edge @ wave), axis=0).imag
        last = t
    final = expm_multiply(-1j*h, start)
    quiet = np.exp(-1j*diagonal[:, None])*start

    def histogram(vector):
        return np.array([np.sum(abs(vector[at_plane == r])**2, axis=0)
                         for r in range(-2, 3)])

    before, after, stopped = [histogram(v) for v in (start, final, quiet)]
    difference = np.arange(-2, 3) @ (after-before)
    if np.max(abs(difference-rates.sum(axis=0))) > 1e-10:
        raise ArithmeticError("Released and integrated changes disagree")
    return dict(before=before, after=after, frozen=stopped, inward=rates)


def measure(n, q, data, rng):
    """Use one signed home reading and the store latch. No conditioning on arrival."""
    values = np.arange(-2, 3)
    field = np.r_[values-q/n, values]
    total = np.tile(values, 2)
    result = {}
    for step in ("before", "after", "frozen"):
        probabilities = np.vstack([part[step] for part in data])
        if np.max(abs(probabilities.sum(axis=0)-1)) > 1e-11:
            raise ArithmeticError("A charge outcome is missing")
        observed = np.array([rng.multinomial(read.TRIALS, row)/read.TRIALS
                             for row in probabilities.T])
        result[step] = dict(charge=observed @ total, outward=-3*(observed @ field),
                            success=observed[:, :5].sum(axis=1),
                            radius=np.sum(abs(total))*read.ERROR/2,
                            field_radius=3*np.sum(abs(field))*read.ERROR/2)
    return result


def solve(n):
    k, costs = ring.components(n, (n, n), 1)
    _, vectors = ring.diagonalize(k, costs, plane.KAPPA, 2)
    generators = {home: np.random.default_rng([2026120202, home, 55-n])
                  for home in geometry.HOMES}
    result = {}
    for q in SIGNS:
        moved, missed = launch(n, q, vectors[:, 0])
        paths = (channel(n, q, moved), channel(n, 0, missed))
        observed = {home: measure(n, q, paths, rng) for home, rng in generators.items()}
        result[q] = paths, observed
    return result


if __name__ == "__main__":
    for length in (4, 3):
        for charge, (paths, reports) in solve(length).items():
            print(length, charge)
            for path in paths:
                print("initial", np.arange(-2, 3) @ path["before"],
                      "released", np.arange(-2, 3) @ path["after"],
                      "integrated", path["inward"])
            for name, record in reports.items():
                print(name, record["after"])
