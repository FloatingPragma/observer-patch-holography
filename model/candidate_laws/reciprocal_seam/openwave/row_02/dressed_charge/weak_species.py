"""Transmit a lower-line spin comparison through one fixed signed bridge."""

from math import log, sqrt
import json

import numpy as np
from scipy.special import jv

from . import weak_family as f

SEED = 79044661258229
ATTEMPTS = 2**48
WAIT = 66
ORDER = 1500
BINS = (2, 4)
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
AXES = ((-1, -18, -9), (17, 3, -9))


def charts(pole, k):
    """Match the charged and singlet phases using local removal of one lower."""
    p = f.modes(pole, k)[:, 0]
    table = np.zeros((12, 12), complex)
    i, j = np.array(f.w.PAIRS).T
    table[i, j] = table[j, i] = p
    u = table[pole]+table[pole, f.w.ob.chamber()[2]]
    u /= np.linalg.norm(u)
    blank = (u[None, :]-u[:, None])/sqrt(24)
    charged = (2*table[None, :, :]-table[:, :, None]-table[:, None, :])/sqrt(66)
    return blank, charged


def endpoints(words, left, right, dtype=complex):
    """In this release the two equal letters are U and the other three are L."""
    i, j, l, m, n = words.T
    a, x = left
    b, y = right
    src = np.zeros(len(words), dtype=dtype)
    dst = np.zeros_like(src)
    keep = (i < 12) & (j >= 12) & (l < 12) & (n >= 12)
    start, end = keep & (m < 12), keep & (m >= 12)
    src[start] = 5*x[i[start], l[start], m[start]]*b[j[start]-12, n[start]-12]
    dst[end] = 5*a[i[end], l[end]]*y[j[end]-12, m[end]-12, n[end]-12]
    return src, dst


def generator(book, k, l, gain):
    """Same swap graph as the neutral comparison with different charges and backing."""
    words = book[0]
    h = f.generator(book, k, l, 1., gain=gain)
    old = (words[:, :2] >= 12).sum(axis=1)**2/4
    price = ((words[:, 2:] >= 12).sum(axis=1)-1.5)**2/4
    h.setdiag(h.diagonal()+price-old)
    return h


def release(book, k, l, gain, wait=WAIT):
    """Return one transfer amplitude up to the same phase in all four sectors."""
    h = generator(book, k, l, gain)/14
    h.setdiag(h.diagonal()-1)
    src, dst = endpoints(book[0], charts(8, k), charts(10, l))
    orders = np.arange(ORDER+1)
    weights = (-1j)**orders*jv(orders, 14*wait)
    prev, curr = src, h@src
    out = weights[0]*prev+2*weights[1]*curr
    for weight in weights[2:]:
        prev, curr = curr, 2*(h@curr)-prev
        out += 2*weight*curr
    if abs(np.linalg.norm(out)-1) > 1e-10:
        raise ArithmeticError("Check exposure")
    return np.vdot(dst, out)


def transfer(book, gain):
    return np.array([[release(book, k, l, gain) for l in BINS] for k in BINS])


def parked(wait=WAIT):
    """Hold the interior exchanges. A successful history exchanges L with vacancy."""
    overlap = []
    for pole in f.POLES:
        row = []
        for k in BINS:
            blank, charged = charts(pole, k)
            keep = np.arange(12) != pole
            row.append(np.vdot(blank[keep][:, keep], charged[keep, pole][:, keep]))
        overlap.append(row)
    return (1-np.exp(-1j*wait))/2*np.outer(overlap[0], np.conj(overlap[1]))


def comparison(amp, marked=False):
    """Conditional on the common inventory and price flags. Rows are reference axes."""
    y = amp/np.linalg.norm(amp)
    rho = np.outer(y.ravel(), y.ravel().conj())
    if marked:
        rho *= np.kron(np.ones((2, 2)), np.eye(2))
    table = np.zeros((2, 2, 2, 2))
    for i, v in enumerate(AXES):
        ref = np.tensordot(v/np.linalg.norm(v), PAULI, axes=1)
        for j, site in enumerate((PAULI[0], PAULI[2])):
            for p, r in enumerate((-1, 1)):
                for q, s in enumerate((-1, 1)):
                    effect = np.kron(np.eye(2)+r*ref, np.eye(2)+s*site)/4
                    table[i, j, p, q] = np.trace(effect@rho).real
    return table


def score(counts):
    counts = np.asarray(counts)
    n = counts.sum()
    # Settings form the first pair and sign outcomes the second.
    signed = counts*np.array([[1, 1], [1, -1]])[:, :, None, None]*np.array([[1, -1], [-1, 1]])
    value = 4*signed.sum()/n
    error = 8*sqrt(log(256/.01)/(2*n))
    return [float(value-error), float(value+error)]


def bank(rng, amp, marked=False):
    prepared = int(rng.binomial(ATTEMPTS, 1/(660*132)))
    counts = rng.multinomial(prepared, [np.linalg.norm(amp)**2/8]*2+[1-np.linalg.norm(amp)**2/4])
    probs = comparison(amp, marked)/4
    data = np.array([rng.multinomial(n, probs.ravel()).reshape(probs.shape) for n in counts[:2]])
    rates = f.interval(int(sum(counts[:2])), prepared)
    test = score(data.sum(axis=0))
    result = dict(preparation_misses=ATTEMPTS-prepared, refusals=int(counts[2]),
                  signs=data.tolist(), score=test, arrival=rates)
    if not marked and test[0] > 2:
        result["recoverable"] = rates[0]*(1-sqrt(2-test[0]**2/4))
    return result


def run():
    book = f.model()
    rng = np.random.default_rng(SEED)
    common = transfer(book, 1.)
    return dict(seed=SEED, trials=ATTEMPTS, common=bank(rng, common),
                marked=bank(rng, common, True), parked=bank(rng, parked()),
                half=bank(rng, transfer(book, .5)))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
