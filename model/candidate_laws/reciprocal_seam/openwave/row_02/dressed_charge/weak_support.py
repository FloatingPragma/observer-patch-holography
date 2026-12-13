"""Spectral support, angular rank and a two-basis comparison on the priced corridor."""

import argparse
import json
from math import sqrt

import numpy as np
from scipy.sparse import coo_matrix
from scipy.special import betaincinv

from . import weak_corridor as c

WORDS = ((4, 2, 10), (1, 3, 8))
FIELD = np.array([-69, -78, -12, -9, -99, -93])
PRIME = 1009
ROOT = 162
ORDER = 45
TIME = 64
SEED = 79044661258103


def quotient():
    """168 H in per-word coordinates, with the orbit size as inner-product weight."""
    words, index = c.space()
    rep, orbit, pop = c.sectors(words, index, True)
    selected = words[rep]
    rows, cols = [], []
    for i, j in c.EDGES:
        perm = np.arange(c.N)
        perm[i], perm[j] = j, i
        dst = orbit[index[tuple(perm[selected].T)]]
        changed = np.flatnonzero(dst != orbit[rep])
        rows.append(changed.astype(np.int32))
        cols.append(dst[changed].astype(np.int32))
    r, s = np.concatenate(rows), np.concatenate(cols)
    h = coo_matrix((np.full(len(r), -84, np.int64), (r, s)), shape=(len(rep),)*2).tocsr()
    shift = c.shift(selected)
    n = shift//3
    price = (n*(42*n+FIELD)).sum(axis=1)
    h.setdiag(84*np.bincount(r, minlength=len(rep))+price)
    weighted = h.multiply(pop[:, None]).tocsr()
    if (weighted-weighted.T).nnz or abs(h).sum(axis=1).max() > 4368:
        raise ArithmeticError("Check signed exchange and orbit weights")
    if (shift*shift).sum(axis=1).max() != 153 or not np.isin(pop, (1, 2, 4)).all():
        raise ArithmeticError("Check field support and reflections")

    def chart(side):
        triple = (np.array(c.w.WORDS)+side*12).T[:, :, None]
        double = np.arange(12)[None, :]+(1-side)*12
        pos = orbit[index[tuple(triple)+(double,)]]
        a, b = c.ports.numerator()
        cols = [c.w.WORDS.index(word) for word in WORDS]
        v = (ROOT*a[:, cols]+b[:, cols]) % PRIME
        out = np.zeros((len(rep), 2), np.int64)
        np.add.at(out, pos, v[:, None, :])
        return (out*(4//pop[:, None])*pow(4, -1, PRIME)) % PRIME

    return h, chart(0), chart(1)*pop[:, None]


def moments(h, x, y, order=ORDER):
    """The detector columns y include their orbit-size weights."""
    values = []
    for _ in range(order+1):
        values.append(y.T@x % PRIME)
        x = (h@x) % PRIME
    return np.array(values)


def certificate():
    m = moments(*quotient())
    (a, b), (d, e) = m[-1]
    det = int((a*e-b*d) % PRIME)
    if ROOT**2 % PRIME != 10 or m[:-1].any() or not (a and e and det):
        raise ArithmeticError("Check transfer minor and Hankel blocks")
    return dict(order=ORDER, residue=m[-1].tolist(), determinant=det,
                prices_at_least=ORDER+1, dimension_at_least=2*(ORDER+1))


def errors(radius=1e-8, time=TIME):
    """Fixed-effect probability allowance for an even packet supported in a ball."""
    price = radius*sqrt(153)/18
    return dict(price=price, probability=2*(time*price)**2)


def transfer():
    """Sharp-field calculation in orthonormal bases for the two even spaces."""
    b = c.book(True)

    def even(side):
        columns = np.column_stack([b.vector(side, w) for w in WORDS])
        return np.linalg.qr(columns)[0]

    x, y = even(0), even(1)
    return np.column_stack([y.T@c.propagate(b, v, waits=(TIME,))[0] for v in x.T])


def bank(rng, probability, same):
    """Keep the reference projection and all opening and arrival failures."""
    rate, blocks = c.p.source(True)
    n = int(rng.binomial(c.p.STARTS, rate*(10/12)*(6/12), blocks).sum())
    prepared = int(rng.binomial(n, .5))
    arrivals = int(rng.binomial(prepared, probability))
    hits = int(rng.binomial(arrivals, same))
    lo = float(betaincinv(hits, arrivals-hits+1, .01/8192)) if hits else 0.
    return dict(counts=[blocks*c.p.STARTS-n, n-prepared, prepared-arrivals,
                        arrivals-hits, hits], lower=lo)


def bell(matrix):
    """Choose singular charts before the two independent agreement tests."""
    rng = np.random.default_rng(SEED)
    u, s, vh = np.linalg.svd(matrix)
    probability = float(s@s/2)
    delta = errors()["probability"]
    if probability <= delta:
        raise ArithmeticError("Packet allowance too large for conditioning")
    # Receiver rows and reference columns. The reference rotates in the
    # conjugate basis, so the two coefficient transforms give U* M V.
    state = (u.conj().T@matrix@vh.conj().T).ravel()/sqrt(2*probability)
    density = np.outer(state, state.conj())
    ideal = np.eye(2).ravel()/sqrt(2)
    fidelity = float((ideal@density@ideal).real)

    def witness(copied):
        rho = density.copy()
        if copied:
            rho[:2, 2:] = rho[2:, :2] = 0
        h = np.array([[1., 1.], [1., -1.]])/sqrt(2)
        change = np.kron(h, h)

        def agreement(d):
            return float(np.clip((d[0, 0]+d[3, 3]).real, 0, 1))

        if abs(agreement(rho)-1) > 1e-12:
            raise ArithmeticError("Singular chart mismatch")
        same = agreement(change@rho@change.T)
        if copied:
            if abs(same-.5) > 1e-12:
                raise ArithmeticError("Index copy failed to remove coherence")
            same = .5
        first = bank(rng, probability, 1.)
        second = bank(rng, probability, same)
        return dict(direct=first, complementary=second,
                    fidelity_lower=first["lower"]+second["lower"]-1)

    return dict(seed=SEED, time=TIME, singular=s.tolist(), arrival=probability,
                fidelity=fidelity, packet_fidelity_lower=fidelity-2*delta/(probability-delta),
                coherent=witness(False), copied=witness(True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bell", action="store_true")
    args = parser.parse_args()
    output = dict(exact=certificate(), packet=errors())
    if args.bell:
        output["sharp"] = bell(transfer())
    print(json.dumps(output, indent=2, allow_nan=False))
