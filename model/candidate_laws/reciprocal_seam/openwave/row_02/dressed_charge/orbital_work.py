"""A charge-only pulse cycle on the two stationary lines. All exits contribute."""

from fractions import Fraction as F
from functools import cache
import json
from math import factorial, log, sqrt

import numpy as np

from . import orbital_balance as ob

DEGREE = 64
ATTEMPTS = 2**40
SEED = 79044661258008
SPIN = np.array([[1, 1], [1, -1]])
PROBES = np.array([[1, 0], [0, 1], [1, 1], [1, 1j]], dtype=complex)
PROBES /= np.linalg.norm(PROBES, axis=1)[:, None]


def require(test, reason):
    if not test:
        raise ValueError(reason)


@cache
def basis():
    """Columns B, (D-I)B with common four-column Gram matrix."""
    h2, p60, opposite = ob.chamber()
    d = h2 - 10*ob.UNIT
    b = p60 @ ob.insert(10, ob.reference(10))
    c = np.column_stack((b, (d-ob.UNIT) @ b))
    gram = 600*(np.eye(4, dtype=int)+1)
    require(np.array_equal(c.T @ c, np.kron(np.eye(2, dtype=int), gram)), "Basis")
    require(np.array_equal(p60 @ c, 60*c) and np.trace(p60) == 480, "Selected lines")
    require(np.array_equal(d @ c, c @ np.kron(SPIN, np.eye(4, dtype=int))), "Line action")
    require(np.all((-d == 0) | (-d == 1)) and np.all(d.sum(axis=1) == -10), "Generator")
    neighbours = np.nonzero(d)[1].reshape(len(c), 10)
    adjacent = ob.marker.geometry()[0]
    masks = 2*(np.eye(12, dtype=int)+adjacent)[:, [i for i, _ in ob.WORDS]]-1
    require(np.array_equal(masks[opposite], -masks), "Complementary phases")
    return c.astype(object), gram.astype(object), neighbours, masks[np.arange(12) < opposite]


def propagate(columns, neighbours, multiplier):
    """Integer real and imaginary parts with common denominator 3^n n!."""
    real, imag, term = columns.copy(), np.zeros_like(columns), columns
    for k in range(1, DEGREE+1):
        term = multiplier * term[neighbours].sum(axis=1)
        real *= 3*k
        imag *= 3*k
        if k % 2:
            imag += term if k % 4 == 1 else -term
        else:
            real += term if k % 4 == 0 else -term
    return real, imag


@cache
def form(multiplier):
    """Return exact numerators of the two by two polynomial work and a tail bound."""
    require(multiplier in (2, 4), "Expected four times the exchange gain")
    c, gram, neighbours, masks = basis()
    # Each complementary pair cancels the cross term between the two parts
    # (3U+ZUZ)/4 and i sqrt(3) (UZ-ZU)/4 of the pulse cycle.
    words = np.concatenate([c]+[m[:, None]*c for m in masks], axis=1)
    rr, ii = (np.hsplit(v, len(masks)+1) for v in propagate(words, neighbours, multiplier))
    scale = 3**DEGREE * factorial(DEGREE)
    real = np.zeros((8, 8), dtype=object)
    imag = np.zeros_like(real)
    for k, mask in enumerate(masks, start=1):
        z = mask[:, None]
        for factor, x, y in [(1, 3*rr[0]+z*rr[k], 3*ii[0]+z*ii[k]),
                             (3, rr[k]-z*rr[0], ii[k]-z*ii[0])]:
            dx = -x[neighbours].sum(axis=1)
            dy = -y[neighbours].sum(axis=1)
            real += factor*(x.T @ dx+y.T @ dy)
            imag += factor*(x.T @ dy-y.T @ dx)
    avg = len(masks)*16*scale**2
    real -= avg*np.kron(SPIN, gram)
    reduced = []
    for full in (real, imag):
        block = full[::4, ::4]
        require(np.array_equal(full*1200, np.kron(block, gram)), "Orientation dependence")
        reduced.append(block*multiplier)
    re, im = reduced
    require(np.array_equal(re.T, re) and np.array_equal(im.T, -im), "Non-Hermitian")
    denominator = avg*1200*8
    tail = F(10*multiplier, 3)**(DEGREE+1)/factorial(DEGREE+1)
    error = 5*tail*(2+tail)
    require(error < F(1, 10**15), "Propagation error")
    return re, im, denominator, error


def negative(re, im, denominator, margin):
    """Sylvester's criterion for the polynomial plus the positive margin."""
    x = F(re[0, 0], denominator)+margin
    y = F(re[1, 1], denominator)+margin
    return x < 0 and x*y > F(re[0, 1]**2+im[0, 1]**2, denominator**2)


def matrix(multiplier):
    re, im, denominator, error = form(multiplier)
    if multiplier == 4:
        require(negative(re, im, denominator, F(18736, 10**6)+error), "Work sign")
    else:
        require(F(re[1, 1], denominator) > F(127, 1000)+error, "Half gain control")
    return (re/denominator).astype(float)+1j*(im/denominator).astype(float)


def reconstruct(values):
    a, b, x, y = values
    z = x-(a+b)/2 - 1j*(y-(a+b)/2)
    return np.array([[a, z], [z.conjugate(), b]])


def detector(multiplier, rng):
    """Sample source failures and both swap outcomes from computed probabilities."""
    g = multiplier/4
    m = matrix(multiplier)
    blank = 5*np.eye(2)+SPIN/2
    banks, observed = [], []
    for vector in PROBES:
        readings = []
        for meter in (blank, blank+m/g):
            odd = float((vector.conj() @ meter @ vector).real/30)
            require(0 <= odd <= 1, "Odd probability")
            herald = int(rng.binomial(ATTEMPTS, .5))
            projected = int(rng.binomial(herald, 1/12))
            keep = int(rng.binomial(projected, (1-1/sqrt(2))/2))
            require(keep > 0, "Empty detector bank")
            hits = int(rng.binomial(keep, odd))
            banks.append(dict(herald_miss=ATTEMPTS-herald, selector_miss=herald-projected,
                              filter_miss=projected-keep, odd=hits, even=keep-hits,
                              odd_probability=odd))
            readings.append(hits/keep)
        observed.append(30*g*(readings[1]-readings[0]))
    estimate = reconstruct(observed)
    least = min(b["odd"]+b["even"] for b in banks)
    radius = sqrt(log(32/.01)/(2*least))+1e-12
    bound = 60*g*(1+2*sqrt(2))*radius
    eigen = np.linalg.eigvalsh(estimate)
    require((eigen[1]+bound < 0 if multiplier == 4 else eigen[1]-bound > 0), "Count test")
    return dict(gain=g, counts=banks, estimated_eigenvalues=eigen.tolist(), error=bound,
                computed_eigenvalues=np.linalg.eigvalsh(m).tolist(),
                stationary_work=[float(np.trace(m @ (np.eye(2)+s*SPIN/sqrt(2))).real/2)
                                 for s in (-1, 1)])


def run():
    rng = np.random.default_rng(SEED)
    return dict(seed=SEED, attempts_per_bank=ATTEMPTS, simulated=[detector(k, rng) for k in (4, 2)])


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
