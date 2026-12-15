"""What four outside holders can forecast with one visit and no replacements."""

from functools import lru_cache
from itertools import permutations, product
import json
from pathlib import Path

import numpy as np
from sympy import Matrix, Rational, diag
from . import steady_window as w, six_way as sw, steady_source as s, one_visit

OUT = Path(__file__).with_suffix(".json")
OUTSIDE = (0, 1, 4, 5)
UNIT = 10**11


def moments():
    """Tr(B U) for every permutation U and B=I, Re F, Im F,..., Im F^7."""
    z = np.stack(
        [
            np.array([sw.trace(y) for y in w.GROUP], dtype=object),
            np.zeros(720, dtype=object),
        ]
    )
    rows = [2 * z]
    rev = [w.LOC[tuple(y)] for y in np.argsort(w.GROUP, axis=1)]
    for _ in range(7):
        for j in (1, 3, 0, 2, 4):
            # Left multiply by 2 T_j, cycling T_j through the trace.
            a, b = z
            u, v = z[:, w.RIGHT[j]]
            z = np.array([a + b + u - v, b - a + u + v], dtype=object)
        a, b = z
        rows.append(np.array([a + a[rev], b - b[rev]], dtype=object))
        rows.append(np.array([b + b[rev], a[rev] - a], dtype=object))
    # rows[k] also includes the factor 2*32^ceil(k/2).
    return np.stack(rows)


@lru_cache(maxsize=1)
def tables():
    x = moments()
    d = diag(*(Rational(1, 2 * 729 * 32 ** ((k + 1) // 2)) for k in range(15)))
    # Include both imaginary and real moments of all 24 outside permutations,
    # before A and before B, without assuming invariance of a measured sample.
    ids = [
        w.LOC[tuple(dict(zip(OUTSIDE, t, strict=True)).get(j, j) for j in range(6))]
        for t in permutations(OUTSIDE)
    ]
    outside = np.zeros((2, 720, 24), dtype=object)
    outside[0, ids, np.arange(24)] = 1

    def trace_pair(y):
        return d * Matrix(x[:, 0] @ y[0] - x[:, 1] @ y[1])

    def both(y):
        return trace_pair(y).row_join(trace_pair(np.stack([-y[1], y[0]])))

    h = both(outside)
    for j in (1, 3):
        outside = w.twice(outside, j)
    h = h.row_join(both(outside) / 4)
    rates = trace_pair(w.probes()[:, :, :4]) * diag(
        *(Rational(1, k) for k in (8, 4, 8, 4))
    )
    total = 10 * rates[:, 0] + 4 * rates[:, 1] + 2 * rates[:, 2]
    return h.T, rates.row_join(total).T


@lru_cache(maxsize=1)
def arms():
    h, r = tables()

    def direction(j, k):
        # Lexicographic free variables. The later column gives the stronger signal.
        v = h.col_join(r.row(j)).nullspace()[-1]
        v = v / sum(map(abs, v))
        return v if (r.row(k) * v)[0] > 0 else -v

    return dict(
        total_fixed=direction(4, 3),
        repeat_fixed=direction(1, 3),
        score_fixed=direction(3, 1),
    )


def coefficients():
    # Word order: outside letters at launch, then both replies just after A.
    a, b, c, d, u, v = s.WORDS.T

    def eq(x, y):
        return (x == y).astype(int)

    o = 1 - eq(a, b) - eq(c, d)
    m = 3 - 2 * (eq(b, u) + eq(c, v))
    i = 1 - 2 * (4 * eq(u, v) - 2 * eq(b, v) - 2 * eq(u, c) + eq(b, c))
    return np.stack([o, m, i, o + m + i, 10 * o + 4 * m + 2 * i])


def density(v):
    # Polynomial preparation for direct checks. Work in each count sector.
    out = np.zeros((729, 729), complex)
    for ids in s.groups():
        f, _ = s.active(s.WORDS[ids])
        u = np.eye(len(ids), dtype=complex)
        y = float(v[0]) * u
        for a, b in zip(v[1::2], v[2::2], strict=True):
            u = f @ u
            term = complex(float(a), -float(b)) * u
            y += (term + term.conj().T) / 2
        out[np.ix_(ids, ids)] = y / 729
    return out


def histories(y):
    # Diagonal in the common basis. Each recorded outside letter takes its
    # old or its partner's incoming value with weight 1/2, independently.
    a, b, i, j, c, d = s.WORDS.T
    z = np.zeros(729)
    for left, right in product((b, i), (c, j)):
        ix = s.index(np.array([a, b, c, d, left, right]).T)
        z += np.bincount(ix, weights=y, minlength=729) / 4
    return z


@lru_cache(maxsize=1)
def settings():
    return [np.kron(u, np.kron(u, u)) for u in one_visit.bases()]


def diagonal(rho):
    z = np.zeros(729)
    for p in settings():
        u = np.kron(p, p)
        z += np.sum(u.conj() * (rho @ u), axis=0).real / 4
    return z


def decode(x):
    y = np.asarray(x, dtype=float)
    if (
        y.shape != (729,)
        or not np.all(np.isfinite(y))
        or np.min(y) < 0
        or not 0 < y.sum() < np.inf
    ):
        raise ValueError(
            "supply 729 finite nonnegative word counts with positive total"
        )
    return coefficients() @ (y / y.sum())


def pack(x):
    return np.rint(np.asarray(x) * UNIT).astype(np.int64).tolist()


def report():
    _, r = tables()
    base = histories(diagonal(s.reference()))
    results = {}
    for name, v in arms().items():
        h = histories(density(v).diagonal().real)
        results[name] = dict(
            coefficients=list(map(str, v)),
            slopes=list(map(str, r * v)),
            minus=pack(base - h / 32),
            plus=pack(base + h / 32),
        )
    return dict(
        scale=UNIT,
        order=["o", "m", "i", "Q", "total"],
        reference=pack(base),
        arms=results,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
