"""Cross response between the charged endpoint lines after removing local price shifts."""

import argparse
import json
from math import log, sqrt

import numpy as np
from sympy import Matrix

from . import weak_polarization as u

c = u.c
PRIME = 1009
ROOT = 162
START = 45
WIDTH = .125
ENERGIES = np.arange(12, 28)/5
ORDER = 3270
SEED = 79044661258124
TRIALS = 2**74
BLOCK = 2**60
ROUNDING = 1e-11


def coefficients():
    """Laurent coefficients for 168 H. Project out both entire endpoint lines."""
    b = u.book()
    h = b.kinetic
    h.data = (h.data*168).astype(np.int64)
    n = c.shift(b.words, third=True)//3
    bias = (n*(42*n+np.array([-69, -78, -12, -9, -99, -93, 0, 0]))).sum(axis=1)
    if np.max(abs(168*b.energy-bias)) > 1e-12:
        raise ArithmeticError("Check signed writes")
    h.setdiag(h.diagonal()+bias)
    if abs(h).sum(axis=1).max() >= 5000 or ROOT**2 % PRIME != 10:
        raise ArithmeticError("Check reduction")
    a, d = c.ports.numerator()
    v = (ROOT*a[:, :4]+d[:, :4]) % PRIME
    gram = Matrix(12*(v.T@v) % PRIME)
    inverse = np.array(gram.inv_mod(PRIME), np.int64)
    r, t = b.positions(0), b.positions(1)
    x = np.zeros((len(b.words), 4), np.int64)
    x[r] = v[:, None, :]
    out = []
    for _ in range(START+15):
        x = (h@x) % PRIME
        for rows in (r, t):
            # For either end compute the amplitude before erasing the line.
            m = (v.T@x[rows].sum(axis=1)) % PRIME
            x[rows] = (x[rows]-(v@(inverse@m % PRIME))[:, None, :]) % PRIME
        out.append(m)
    return int(gram.det() % PRIME), np.array(out)


def certificate():
    gram, seq = coefficients()
    m = seq[START-1:].reshape(16, 16)
    det = int(Matrix(m).det() % PRIME)
    if not det or seq[:START-1].any() or not seq[START-1, 0, 0]:
        raise ArithmeticError("Inconclusive cross-response minor")
    return dict(gram=gram, orders=[START, START+15], determinant=det,
                dimension=16, interior_prices_at_least=START-1)


def setup(priced):
    """Orthonormal endpoint charts, including the opposite uniform double."""
    b = u.book()
    h = b.kinetic
    h.setdiag(h.diagonal()+priced*b.energy-12)
    h.data /= 15
    x = np.zeros((len(b.words), 8))
    basis, spin = u.frame()
    for i in (0, 1):
        x[b.positions(i), 4*i:4*i+4] = basis[:, None, :]/sqrt(12)
    return h, x, u.launch(spin)


def projected(h, x, order):
    """Endpoint blocks of Chebyshev polynomials using the double-angle identities."""
    a, b = x, h@x
    terms = [np.eye(x.shape[1]), a.T@b]
    for _ in range(order//2):
        terms.append(2*b.T@b-terms[0])
        a, b = b, 2*(h@b)-a
        terms.append(2*a.T@b-terms[1])
    return np.array(terms[:order+1])


def kernel(energies, width, series):
    """Predict quadratures of i times width times the retarded resolvent."""
    z = (np.asarray(energies)+1j*width-12)/15
    root = np.sqrt(z*z-1)
    root = np.where(abs(z-root) < 1, root, -root)
    q = z-root
    n = len(series)
    weights = (2j*width/(15*root))[:, None]*q[:, None]**np.arange(n)
    weights[:, 0] /= 2
    tail = 2*width/(15*abs(root))*abs(q)**n/(1-abs(q))
    return np.einsum("ij,jab->iab", weights, series), float(tail.max())


def detune(b):
    """Raise R's line and lower T's line, without changing either coupling."""
    k = np.diag([1]*4+[-1]*4)
    return np.linalg.inv(np.linalg.inv(b)+1j*k)


def sample(rng, b):
    """Aggregate the two pointer signs for each complex upper-triangle entry."""
    i, j = np.triu_indices(8)
    counts = []
    for m in b:
        x = m[i, j]
        probs = (1+np.stack([x.real, x.imag], axis=1))/2
        # The second sum can exceed a machine integer.
        y = rng.binomial(BLOCK, probs, size=(TRIALS//BLOCK//4, 4, len(i), 2))
        counts.append(y.sum(axis=1).sum(axis=0, dtype=object).tolist())
    return counts


def read(counts, launch, precision):
    """Use only the two pointer histograms and the calibrated error allowance."""
    i, j = np.triu_indices(8)
    a = 2*np.array(counts, float)/TRIALS-1
    if a.shape != (len(ENERGIES), len(i), 2) or np.any(abs(a) > 1):
        raise ValueError("Check both quadratures at all settings")
    b = np.zeros((len(a), 8, 8), complex)
    b[:, i, j] = b[:, j, i] = a[:, :, 0]+1j*a[:, :, 1]
    eps = sqrt(log(8192/.01)/(2*TRIALS))+1e-14
    error = 16*sqrt(2)*eps+precision
    least = np.linalg.svd(b, compute_uv=False)[:, -1]
    if min(least) <= error:
        return dict(resolved=False)
    uncertainty = WIDTH*error/(least*(least-error))
    kernel = -1j*WIDTH*np.linalg.inv(b)[:, 4:, :4]
    spin = (kernel@launch).reshape(len(a), 8)
    singular = np.linalg.svd(spin, compute_uv=False)
    radius = float(np.linalg.norm(uncertainty))
    return dict(resolved=True, least=float(min(least)), singular=singular.tolist(),
                radius=radius, dimension_lower=int(sum(singular > radius)),
                raw_norm=float(np.linalg.norm(b[:, 4:, :4])),
                corrected_norm=float(np.linalg.norm(spin)))


def observe(b, launch, tail, priced=True):
    """Do the same measurement with shifted endpoints and a copied location."""
    rng = np.random.default_rng(SEED+int(not priced))
    if np.max(abs(b-b.transpose(0, 2, 1))) > ROUNDING:
        raise ArithmeticError("Check reciprocity")
    changed = detune(b)
    factor = 2*(1+max(np.linalg.norm(changed, ord=2, axis=(1, 2))))
    marked = b.copy()
    marked[:, :4, 4:] = marked[:, 4:, :4] = 0.
    records = dict(seed=SEED+int(not priced), trials=TRIALS, priced=priced,
                   energies=ENERGIES.tolist(), width=WIDTH, tail=tail)
    for name, value, gain in (("original", b, 1.), ("shifted", changed, factor),
                              ("marked", marked, 1.)):
        counts = sample(rng, value)
        precision = gain*(tail+ROUNDING)+1e-14
        records[name] = dict(counts=counts, precision=precision,
                             **read(counts, launch, precision))
    return records


def run(priced=True):
    h, x, launch = setup(priced)
    series = projected(h, x, ORDER)
    b, tail = kernel(ENERGIES, WIDTH, series)
    return observe(b, launch, tail, priced)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--measure", action="store_true")
    mode.add_argument("--park", action="store_true")
    args = parser.parse_args()
    out = run(not args.park) if args.measure or args.park else certificate()
    print(json.dumps(out, allow_nan=False, indent=2))
