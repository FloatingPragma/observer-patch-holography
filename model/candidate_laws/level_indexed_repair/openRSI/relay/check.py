"""Full outcome tables for a chain with one permanent measurement per relay."""

from fractions import Fraction as F
from itertools import product

import numpy as np

DELTA = F(1, 128)
ID = np.eye(2)
Z, X = np.diag([1, -1]), ID[::-1]
A = (Z, X)
U = np.cos(np.pi/8)*Z + np.sin(np.pi/8)*X
SIGNS = np.array([*product((1, -1), repeat=2), (0, 0), (0, 0)])
BELL = [(np.eye(4)+a*np.kron(Z, Z)) @ (np.eye(4)+b*np.kron(X, X))/4
        for a, b in SIGNS[:4]]


def close(x, y):
    np.testing.assert_allclose(x, y, rtol=1e-10, atol=1e-12)


def instrument():
    flags = []
    for s in A:
        h = U @ (ID+s) @ U / 2
        flags.append(float(DELTA)*np.kron(h, h))
    e, q = np.linalg.eigh(np.eye(4)-sum(flags))
    close(e, [1-1.5*float(DELTA), 1-0.5*float(DELTA), 1, 1])
    d = (q*np.sqrt(e)) @ q.T
    effects = np.array([d @ p @ d for p in BELL] + flags)
    close(effects.sum(axis=0), np.eye(4))
    assert min(np.linalg.eigvalsh(effects).ravel()) > -1e-12
    assert list(np.linalg.matrix_rank(effects, tol=1e-10)) == [1]*6
    assert np.linalg.matrix_rank(effects.reshape(6, 16), tol=1e-10) == 6
    return effects.reshape(6, 2, 2, 2, 2)


def tables(m, v):
    """Contract the actual edges and measurements. No reduction to a wing POVM."""
    vec = U.flatten()/np.sqrt(2)
    rho = v*np.outer(vec, vec)+(1-v)*np.eye(4)/4
    e = instrument()
    step = np.einsum("oabcd,debf->ocaef", e, rho.reshape(2, 2, 2, 2))
    ends = [(ID+v*p)/2 for p in A]
    data = {}
    for x in range(2):
        tau = ends[x]
        for _ in range(m):
            tau = np.einsum("...ca,ocaef->...oef", tau, step, optimize=True)
        for z in range(2):
            last = np.einsum("oabcd,db->oca", e, ends[z])
            p = np.einsum("...ca,oca->...o", tau, last, optimize=True)
            assert p.shape == (6,)*(m+1) and p.min() >= -1e-14
            close(p.sum(), 1)
            data[x, z] = p
    return data


def window(data, m, j):
    scores = np.zeros(2)
    for x, z in product(range(2), repeat=2):
        table = data[x if j == 1 else 0, z if j == m-1 else 0]
        key = [slice(None)]*(m+1)
        if j >= 2:
            key[j-2] = 4+x
        if j <= m-2:
            key[j+2] = 4+z
        outer = tuple(k for k in range(m+1) if abs(k-j) > 2 and key[k] == slice(None))
        observed = table.sum(axis=outer)[tuple(k for i, k in enumerate(key) if i not in outer)]
        assert observed.shape == (6, 6, 6)
        den = observed.sum()
        assert den >= (float(DELTA)/4)**2 - 1e-14
        e = np.einsum("abc,a,bi,c->i", observed, SIGNS[:, x], SIGNS, SIGNS[:, z])/den
        scores += e*np.array([1, (-1)**(x+z)])/4
    return scores


def check():
    v = F(19, 20)
    assert 1-3*DELTA/2 > (1-DELTA)**2
    margin = v**4/2 - 6*DELTA
    assert margin > 0 and 8*margin**2 > 1
    # Unnormalized labels have a zero value on each in-triple flag.
    for visibility in (float(v), 1., 0.8, 0.):
        scores = []
        for m in range(2, 6):
            data = tables(m, visibility)
            scores.extend(window(data, m, j) for j in range(1, m))
        for pair in scores:
            close(pair, scores[0])
        values = np.array(scores)
        loss = 6*(1-np.sqrt(1-1.5*float(DELTA)))
        assert np.max(abs(values-visibility**4/2)) < loss
        score = sum(abs(values[0])**(2/3))
        assert (score > 1) == (visibility >= float(v))
        print(f"v={visibility:.2f}   I={values[0, 0]:.9f}   J={values[0, 1]:.9f}   F={score:.9f}")
    # A forbidden common source can match the ideal scores classically.
    flags = [np.array([1, s]) for s in (1, -1)]
    parts = [np.array([(a.sum()/2)**2, ((a[0]-a[1])/2)**2]) for a in flags]
    close(np.mean(parts, axis=0), [0.5, 0.5])


if __name__ == "__main__":
    check()
