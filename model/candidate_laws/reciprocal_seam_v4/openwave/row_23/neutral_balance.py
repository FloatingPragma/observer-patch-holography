"""Exact exchange budget on six live neutral slots with three uppers."""

import json
from itertools import product
from pathlib import Path

from flint import fmpz_mat
import numpy as np

OUT = Path(__file__).with_suffix(".json")
WORDS = [s for s in product((0, 4), repeat=6) if s.count(4) == 3]
ID = np.eye(len(WORDS), dtype=complex)


def swap(j):
    return ID[[WORDS.index(s[:j] + (s[j + 1], s[j]) + s[j + 2 :]) for s in WORDS]]


P = np.array([(ID - swap(j)) / 2 for j in range(5)])
T = ID - (1 + 1j) * P
B, A = T[1] @ T[3], T[0] @ T[2] @ T[4]
F = A @ B


def pull(u, x):
    return u.conj().T @ x @ u


M, L = P[1] + P[3], P[0] + P[4]
WALL = pull(B, L)
G = M + WALL + pull(B, P[2])
ENDS = [P[a] + 2 * (pull(T[a], P[b]) - P[b]) for a, b in ((1, 0), (3, 4))]
W = sum(ENDS)


def ordered(parity):
    total = 2 * L
    for j in range(4):
        a, b = (j, j + 1) if j % 2 == parity else (j + 1, j)
        total += P[a] + 2 * pull(T[a], P[b])
    return total


Q, Q_AFTER = ordered(1), ordered(0)


def budget():
    assert np.array_equal(pull(B, Q_AFTER), Q)
    assert np.array_equal(pull(A, Q), Q_AFTER)
    assert np.array_equal(Q, 2 * G + 3 * WALL + pull(F, W) - W)
    for w in ENDS:
        assert not np.any(2 * w @ w @ w - 2 * w @ w - 3 * w)


def basis(sites):
    """Hermitian matrix units on designated sites, identity elsewhere."""
    bits = np.array(WORDS) // 4
    rest = sorted(set(range(6)) - set(sites))
    local = bits[:, sites] @ (2 ** np.arange(len(sites)))
    other = bits[:, rest] @ (2 ** np.arange(len(rest)))
    same = other[:, None] == other
    for i in range(2 ** len(sites)):
        for j in range(i, 2 ** len(sites)):
            e = same & (local[:, None] == i) & (local == j)
            if not e.any():
                continue
            if i == j:
                yield e.astype(float)
            else:
                yield e.astype(float) + e.T
                yield 1j * e - 1j * e.T


def flat(rows, scale=1):
    """Real Hilbert-Schmidt coordinates, integer after clearing dyadic factors."""
    x = np.asarray(rows).reshape(len(rows), -1)
    z = scale * np.hstack((x.real, x.imag))
    assert np.array_equal(z, np.rint(z)) and np.max(abs(z)) < 2**40
    return fmpz_mat(z.astype(np.int64).tolist())


def local_ranks(width):
    rows = np.array(
        [x for i in range(7 - width) for x in basis(list(range(i, i + width)))]
    )
    return [flat(rows).rank(), flat(rows @ F - F @ rows, 32).rank()]


def kernel(a):
    k, n = a.nullspace()
    return fmpz_mat(k.transpose().tolist()[:n])


def steady_basis():
    """Rows are 400 real then 400 imaginary entries, each in WORDS row order."""
    rows = np.array(list(basis(list(range(6)))))
    y = kernel(flat(rows @ F - F @ rows, 32).transpose()) * flat(rows)
    outer = list(basis([0, 1, 4, 5]))
    fixed = flat(outer + [pull(B, x) for x in outer], 16) * y.transpose()
    diffs = kernel(fixed) * y
    return y, diffs


def steady():
    y, diffs = steady_basis()
    # Orthogonal projection onto all sweep invariants, including degeneracies.
    gram = y * y.transpose()
    pinned = gram.solve(y * flat([G], 8).transpose()).transpose() * y
    i = WORDS.index((0, 4, 0, 4, 0, 4))
    element = pinned[0, 20 * i + (19 - i)] / 8
    # Each active sign is invariant under its own layer.
    assert (flat([P[1] - P[3], P[0] - P[4]], 2) * y.transpose()).is_zero()
    assert (flat([Q - 2 * G], 8) * diffs.transpose()).is_zero()
    rank = (flat([P[1], P[2]], 2) * diffs.transpose()).rank()
    return {
        "stationary_dimension": y.nrows(),
        "matched_dimension": diffs.nrows(),
        "matched_b_c_rank": rank,
        "steady_extension_real_entry": str(element),
    }


def visits(sign):
    """Unmeasured until each terminal parity. Visit one is B."""
    i = WORDS.index((0, 4, 0, 4, 0, 4))
    v = ID[i] + sign * ID[19 - i]
    out = []
    for u, parity in [(B, 1), (A, 0)] * 3:
        out.append([float((v.conj() @ p @ v).real / 2) for p in P[parity::2]])
        v = u @ v
    return out


def receipt():
    budget()
    return dict(
        scope="Prepared three-upper sector. Prices in pi/4 per local count.",
        local_span_and_commutator=[local_ranks(k) for k in range(1, 5)],
        plus=visits(1),
        minus=visits(-1),
        **steady(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
