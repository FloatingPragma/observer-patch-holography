"""Independently evolve all retained words, using rotation to reduce the matrices."""

import numpy as np
from scipy.sparse import csr_matrix

from .launch import fourier
from .predict import TICKS, book, book_each
from .world import COUNTS, WORDS


def sectors(w):
    """Shift the occupations by one site and use the incoming residue as the new label."""
    lookup = {tuple(word): i for i, word in enumerate(WORDS)}
    rows = np.array([lookup[tuple(np.roll(word, 2))] for word in WORDS])
    lifts = w.electric[:, :, 3]
    if not np.array_equal(w.electric[rows[:, None], lifts], np.roll(w.electric, 1, axis=2)):
        raise ValueError("The exterior flow breaks cyclic symmetry")
    perm = (13*rows[:, None]+lifts).ravel()
    edge = w.up_links.conj()
    phase = np.prod((edge/abs(edge))**COUNTS, axis=1)*(-1)**COUNTS[:, -1]
    phase = np.repeat(phase*np.exp(-4j*np.angle(edge).mean()), 13)
    # The crossed modes give the sign (-1)^(n_4 (4-n_4)).
    orbits = [np.arange(len(perm))]
    for _ in range(4):
        orbits.append(perm[orbits[-1]])
    keep = np.argmin(orbits, axis=0) == 0
    indices = np.stack(orbits)[:, keep]
    if not np.array_equal(np.sort(indices.ravel()), orbits[0]):
        raise ArithmeticError("Need five-element orbits")
    factors = np.cumprod(phase[indices], axis=0)
    if np.max(abs(factors[-1]-1)) > 1e-10:
        raise ArithmeticError("Spin frame does not close")
    columns = np.tile(np.arange(indices.shape[1]), 5)
    for mode in fourier():
        data = np.roll(factors, 1, axis=0)*mode[:, None]
        yield csr_matrix((data.ravel(), (indices.ravel(), columns)),
                         shape=(len(perm), indices.shape[1]))


def comparison(w, localized, tick):
    """Feed calculated projected means to both readers. Use the projected generator only."""
    visits = sorted(set(TICKS).union(2*k for k in TICKS))
    h = w.generator
    states = {k: np.zeros_like(localized) for k in visits}
    residual = 0.
    for q in sectors(w):
        hq = h @ q
        small = (q.getH() @ hq).toarray()
        residual += np.linalg.norm(hq.toarray()-q @ small)
        energies, vectors = np.linalg.eigh(small)
        overlap = vectors.conj().T @ (q.getH() @ localized)
        for k in visits:
            states[k] += q @ (vectors @ (np.exp(-1j*k*tick*energies)[:, None]*overlap))
    if residual > 1e-8:
        raise ArithmeticError("Rotation does not reduce this generator")

    def signed(a):
        return np.clip(np.stack((a.real, a.imag), axis=-1), -1., 1.)

    early = {k: localized.conj().T @ states[k] for k in TICKS}
    f = fourier()
    pooled = book({k: signed(np.diag(f.conj().T @ d @ f)) for k, d in early.items()})
    each = book_each({k: signed(d) for k, d in early.items()})
    for trial in (pooled, each):
        y = states[trial["read_at"]]
        far = np.isin(np.subtract.outer(np.arange(5), np.arange(5)) % 5, [2, 3])
        exact = np.sum(abs(localized.conj().T @ y)**2*far, axis=0)
        single = COUNTS.max(axis=1) == 1
        counts = ((COUNTS == 0) & single[:, None]) @ far.astype(int)
        inclusive = np.sum(abs(y)**2*np.repeat(counts, 13, axis=0), axis=0)
        if (np.max(abs(y.conj().T @ y-np.eye(5))) > 1e-8
                or np.any(exact > inclusive+1e-9)
                or np.any(np.asarray(trial["lower"]) >
                          (exact.mean() if trial is pooled else exact)+1e-9)):
            raise ArithmeticError("Held-out comparison failed")
        trial.update(matched=exact.tolist(), single_far=inclusive.tolist())
    return {"projection_residual": float(residual), "uniform": pooled, "individual": each}
