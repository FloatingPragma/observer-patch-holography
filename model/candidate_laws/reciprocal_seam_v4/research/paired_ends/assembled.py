"""Bound the two lowest rest prices from adjacent hits after one count."""

from fractions import Fraction
from math import ceil, floor, log, sqrt

import numpy as np
from scipy.linalg import eigh_tridiagonal

from . import guide, read

BUDGET = 8192
ROOT_ERROR = sqrt(log(2*BUDGET/.01)/read.DRAWS)
NUMERIC = 1e-10


def local_amplitudes(edges):
    """Neighbour entries of sin(H) on the scalar path."""
    values, basis = eigh_tridiagonal(np.zeros(len(edges)+1), edges)
    return np.sum(basis[:-1]*basis[1:]*np.sin(values), axis=1)


def contacts(active, *, control=False):
    """Keep the original single-contact law even on the changed path."""
    edges = np.asarray(active, dtype=float)*guide.RATE/4
    edges[1::2] *= -2
    if control:
        edges[1::2] *= 1+.5*(active[:-2:2] & active[2::2])
    return edges


def sample(n, rng, *, control=False):
    """One fresh uniform preparation per trial, with all contacts active."""
    edges = contacts(np.ones(2*n-1, dtype=bool), control=control)
    # The source preserves each spin. The detector sums both outputs.
    p = local_amplitudes(edges)**2
    return rng.binomial(read.DRAWS, p[:, None], size=(len(p), 4)).tolist()


def amplitudes(counts):
    """Enclose both singular values of every one-count transfer block."""
    if len(counts) not in [2*n-1 for n in guide.DEPTHS] or any(
            len(row) != 4 or any(type(k) is not int or not 0 <= k <= read.DRAWS for k in row)
            for row in counts):
        raise ValueError("Incomplete or invalid path counts")
    rates = np.asarray(counts)/read.DRAWS
    first, second, plus, phase = rates.T
    centre = (first+second)/2
    spread = np.sqrt(((first-second)/2)**2+(plus-centre)**2+(phase-centre)**2)
    error = 2*ROOT_ERROR*np.sqrt(rates.max(axis=1))+ROOT_ERROR**2+NUMERIC
    spread += (1+2*sqrt(2))*error
    if np.any(centre <= spread):
        raise ValueError("Unresolved transfer block")
    return np.sqrt(centre-spread), np.sqrt(centre+spread)


def fit(counts):
    """Any scalar trial suffices. Charge the full residual against the data."""
    lower, upper = amplitudes(counts)
    target = (lower+upper)/2
    edges = target.copy()
    for _ in range(10):
        edges += target-local_amplitudes(edges)
    if np.any(edges <= 0) or np.max(edges[1:]+edges[:-1])+NUMERIC > .8:
        raise ValueError("Trial outside the short branch")
    sine = local_amplitudes(edges)
    residual = float(np.max(np.maximum(upper-sine, sine-lower)))
    radius = (residual+NUMERIC)/.325

    def interval(x):
        return (Fraction(floor((float(min(x))-radius)*10**9), 10**9),
                Fraction(ceil((float(max(x))+radius)*10**9), 10**9))

    return interval(edges[::2]), interval(edges[1::2])


def infer(counts):
    """Use only the four hit counts for each ordered edge, including the control."""
    (a, A), (b, B) = fit(counts)
    if not 0 < a <= A < b <= B:
        raise ValueError("No resolved alternating strengths")
    n = (len(counts)+1)//2
    # Reciprocal norms of the full outer product and its lower-left rectangle.
    x, y = a/B, A/b
    low = a*x**(n-1)*(1-x*x)/(1-x**(2*n))
    high = A*y**(n-1)*(1-y*y)/(1-y**n)
    return dict(n=n, near=[float(a), float(A)], far=[float(b), float(B)],
                price=[float(low), float(high)])


def replay():
    rng = np.random.default_rng(1951)
    records = [sample(n, rng, control=changed)
               for changed in (False, True) for n in guide.DEPTHS]
    return [infer(row) for row in records], records


if __name__ == "__main__":
    import argparse
    import json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    reports, hits = replay()
    print(json.dumps(dict(summary=reports, records=hits) if args.raw else reports, indent=2))
