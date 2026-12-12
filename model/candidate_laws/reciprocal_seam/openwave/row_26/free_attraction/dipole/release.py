"""Move a neutral three-colour singlet and a weak lower on a three-arm tree."""

from functools import cache
from itertools import combinations

import numpy as np
from scipy.sparse import coo_matrix, diags, eye
from scipy.sparse.linalg import expm_multiply

from .....electric import CHARGE_THIRDS, repair_terms, swap_term

SITES = tuple(range(10))
STAR = (0, 1, 2, 3)
EDGES = tuple(
    [(0, i) for i in range(1, 4)]
    + [(i, j) for i in range(1, 4) for j in (2 * i + 2, 2 * i + 3)]
)
DIRECTIONS = np.array([[1.0, 0.0], [-0.5, np.sqrt(3) / 2], [-0.5, -np.sqrt(3) / 2]])
POSITIONS = np.vstack(
    [
        np.zeros((1, 2)),
        DIRECTIONS,
        [
            p - q
            for i, p in enumerate(DIRECTIONS)
            for j, q in enumerate(DIRECTIONS)
            if i != j
        ],
    ]
)
ROOTS = [STAR] + [(0, i, 2 * i + 2, 2 * i + 3) for i in range(1, 4)]


def word(weak, colours, medium):
    return tuple(5 if j == weak else 1 if j in colours else medium for j in SITES)


def flux(labels):
    """Tree divergence equals every individual charge. Orient each edge away from 0."""
    d = np.zeros((len(SITES), len(EDGES)), int)
    for i, (a, b) in enumerate(EDGES):
        d[a, i], d[b, i] = 1, -1
    charge = np.asarray(CHARGE_THIRDS)[labels]
    f = np.rint(np.linalg.solve(d[1:], charge[:, 1:].T).T).astype(int)
    assert np.array_equal(f @ d.T, charge)
    return f


@cache
def swaps(medium):
    """Project the native swap to the completely antisymmetric colour line."""
    assert medium in (0, 4)
    basis = [
        word(i, c, medium)
        for i in SITES
        for c in combinations([a for a in SITES if a != i], 3)
    ]
    index = {x: i for i, x in enumerate(basis)}
    tags = np.array(basis)
    f = flux(tags)
    h = coo_matrix((len(basis), len(basis)), dtype=int).tocsr()
    for j, (a, b) in enumerate(EDGES):
        target = tags.copy()
        target[:, [a, b]] = tags[:, [b, a]]
        p = np.array([index[tuple(w)] for w in target])
        # If exactly one colour moves past l others, it contributes
        # (-1)^l. A direct exchange of two colours always contributes -1.
        ca, cb = tags[:, a] == 1, tags[:, b] == 1
        crossed = (tags[:, a + 1 : b] == 1).sum(axis=1)
        odd = (ca & cb) | ((ca ^ cb) & (crossed % 2 == 1))
        signs = np.where(odd, -1, 1)
        s = coo_matrix((signs, (p, np.arange(len(p)))), shape=h.shape)
        mismatch = (tags[:, a] == 0) ^ (tags[:, b] == 0)
        h += (
            eye(len(basis), dtype=int) - s + diags(16 * mismatch.astype(int), dtype=int)
        )
        assert np.array_equal(np.delete(f[p], j, axis=1), np.delete(f, j, axis=1))
        for v in range(len(p)):
            x, y = tags[v, a], tags[v, b]
            t = swap_term(x, y, int(f[v, j]))
            assert (t.left, t.right, t.flux) == (y, x, f[p[v], j])
            (quiet,) = repair_terms(x, y, int(f[v, j]))
            assert (quiet.left, quiet.right, quiet.flux) == (x, y, f[v, j])
    assert (h - h.T).nnz == 0
    lines = np.array(
        [
            [index[word(i, set(cluster) - {i}, medium)] for i in cluster]
            for cluster in ROOTS
        ]
    )
    return tags, f, h.tocsr(), lines


def projective_line(incident, rate=1 / 18):
    """Internal line before release. No externally selected dipole axis."""
    incident = np.array(incident)
    # Use the order of the occupied sites to orient the antisymmetric
    # colour tensor. Moving the weak lower across one colour flips its sign.
    exchange = np.diag([1.5, 2.5, 2.5, 2.5])
    exchange[0, 1:] = exchange[1:, 0] = [-0.5, 0.5, -0.5]
    f = np.array([[-1, -1, -1], [3, -1, -1], [-1, 3, -1], [-1, -1, 3]])
    h = exchange + np.diag(rate * ((f**2).sum(axis=1) + 2 * f @ incident[:3]))
    energies, v = np.linalg.eigh(h)
    return energies, v


def material(medium, incident, rate=1 / 18):
    tags, f, h2, lines = swaps(medium)
    work = ((f**2).sum(axis=1) + 2 * f @ np.asarray(incident)) * rate
    return h2 / 2 + diags(work)


def evolve(medium, incident, launch, times, rate=1 / 18, added=None):
    tags, f, h2, lines = swaps(medium)
    h = material(medium, incident, rate)
    if added is not None:
        h = h + diags(added)
    v = np.zeros(len(tags), dtype=complex)
    v[lines[0]] = launch
    if np.isscalar(times):
        final = expm_multiply(-1j * times * h, v)[None, :]
    else:
        t = np.asarray(times)
        assert np.allclose(t, np.linspace(t[0], t[-1], len(t)))
        final = expm_multiply(-1j * h, v, start=t[0], stop=t[-1], num=len(t))
    prob = abs(final) ** 2
    assert np.max(abs(prob.sum(axis=1) - 1)) < 1e-10
    return prob
