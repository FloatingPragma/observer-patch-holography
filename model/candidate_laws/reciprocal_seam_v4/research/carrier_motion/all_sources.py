"""What can BD distinguish when the sending pair need not be aligned?"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations

import numpy as np

from . import aligned, ends, four_sources
from . import meeting_source as source

SITES = (0, 2, 4, 5, 6)
PAIRS = list(combinations(SITES, 2))
NAMES = ["ABCDEFG"[i] + "ABCDEFG"[j] for i, j in PAIRS]
SCALES = [1, 8, 32, 64, 128, 512, 2048, 64, 256, 1024]
# One witness against resolving an arbitrary mixture by write six.
DIFFERENCE = np.array([0, 82, -4, -39, -128, 0, 64, -100, 79, 46], dtype=np.int64)


def moments(trials):
    # Re-use the very same 128 launches. BD reads its two letters and
    # the agreed probe and reference signs, with no sender location.
    letters = 1 - 2 * ((np.arange(128)[:, None] >> np.arange(6, -1, -1)) & 1)
    q = letters[:, 1] * letters[:, 3]
    p = np.array([letters[:, i] * letters[:, j] for i, j in PAIRS])
    singles = []
    mixed = []
    for row in trials:
        T = np.array(row["terminal"])
        den = 128 * row["unit"] ** 2
        parity = T @ q
        for v in p:
            # Conditional single means vanish by global sign reversal.
            for result in (v, q, v * q):
                assert not (result @ T @ letters).any()
        singles.append([F(int(x), den) for x in p @ parity])
        mixed.append([F(int(x), den) for x in (p * q) @ parity])
    assert not np.any(singles[:2]) and not np.any(mixed[:5])
    return np.array(singles), np.array(mixed)


def inverse(matrix):
    """Return the signed determinant and inverse using rational pivots."""
    n = len(matrix)
    rows = [
        [F(int(v)) for v in r] + [F(int(i == j)) for j in range(n)]
        for i, r in enumerate(matrix)
    ]
    det = F(1)
    for i in range(n):
        j = next(k for k in range(i, n) if rows[k][i])
        if i != j:
            rows[i], rows[j] = rows[j], rows[i]
            det = -det
        t = rows[i][i]
        det *= t
        rows[i] = [q / t for q in rows[i]]
        for k in range(n):
            if i != k:
                v = rows[k][i]
                rows[k] = [x - v * y for x, y in zip(rows[k], rows[i], strict=True)]
    inv = np.array([r[n:] for r in rows])
    assert np.array_equal(inv @ matrix, np.eye(n, dtype=int))
    return det, inv


def euclidean(squared):
    # Twice the Gram, by differences of integer squared ranges.
    # A negative diagonal, or a nonzero coupling to a null vector, rules
    # out a Euclidean representation. Eliminate by exact Schur complements.
    g = squared[1:, :1] + squared[:1, 1:] - squared[1:, 1:]
    g = [[F(int(v)) for v in q] for q in g]
    rank = 0
    while g:
        if g[0][0] < 0:
            return -1
        if g[0][0] == 0:
            if any(g[0]):
                return -1
            g = [q[1:] for q in g[1:]]
        else:
            pole = g[0][0]
            g = [
                [x - q[0] * y / pole for x, y in zip(q[1:], g[0][1:], strict=True)]
                for q in g[1:]
            ]
            rank += 1
    return rank


def distances(archive):
    active = source.inspect(archive)
    # Recover integer p,t offsets from C at the two ends separately.
    tables = []
    for opposite, bank in enumerate(ends.calibration()[:2]):
        pos = four_sources.frame(active, source.FORK, bank, bool(opposite))
        loc = (pos - pos[2])[:, :2] / [np.sqrt(3) * aligned.B, aligned.B]
        pt = np.rint(loc).astype(np.int64)
        np.testing.assert_allclose(
            pt[list(SITES)], loc[list(SITES)], atol=1e-11, rtol=0
        )
        z = pt[np.array(PAIRS)]
        raw = np.minimum.reduce(
            [
                ((z[:, None] - order[None]) ** 2 @ [3, 1]).sum(axis=-1)
                for order in (z, z[:, ::-1])
            ]
        )
        assert not (raw % 2).any()
        tables.append(raw // 2)
    assert np.array_equal(*tables)
    return tables[0]


def charts(squares):
    selected = [PAIRS.index(q) for q in four_sources.PREPARATIONS]
    assert euclidean(squares[np.ix_(selected, selected)]) == 3
    for i in range(10):
        if i not in selected:
            probe = selected + [i]
            assert euclidean(squares[np.ix_(probe, probe)]) == 4
    by_size = {}
    largest = []
    for k in range(4, 11):
        totals = Counter()
        for ix in combinations(range(10), k):
            rank = euclidean(squares[np.ix_(ix, ix)])
            totals[rank] += 1
            if 0 <= rank <= 3:
                if not largest or k > len(largest[0]):
                    largest = []
                largest.append([NAMES[j] for j in ix])
        by_size[str(k)] = {str(key): n for key, n in sorted(totals.items())}
    return {"ranks_by_size": by_size, "largest_at_most_three": largest}


def run(archive, guide):
    r, j = moments(guide["trials"])
    raw = np.vstack([np.ones(10, dtype=int), r[2:8], j[5:8]])
    scaled = raw * np.array(SCALES)[:, None]
    matrix = scaled.astype(np.int64)
    assert np.array_equal(matrix, scaled)
    det, inv = inverse(matrix)
    assert det.denominator == 1
    error = max(abs(inv[:, 1:] * np.array(SCALES[1:])).sum(axis=1))
    assert error < 3341
    earlier = [0, 1, 2, 3, 4, 5, 7, 8]
    assert not (matrix[earlier] @ DIFFERENCE).any()
    controls = []
    for counts in [
        np.maximum(DIFFERENCE, 0),
        np.maximum(-DIFFERENCE, 0),
        np.arange(1, 11),
        *np.eye(10, dtype=int),
    ]:
        w = np.array([F(int(i), int(counts.sum())) for i in counts])
        obs = raw @ w
        estimate = inv @ (obs * SCALES)
        assert np.array_equal(estimate, w)
        predicted = [r[8] @ estimate, j[8] @ estimate]
        # No write-eight term is used in the solution.
        assert predicted == [r[8] @ w, j[8] @ w]
        controls.append(
            {
                "counts": counts.tolist(),
                "observations": list(map(str, obs[1:])),
                "eighth": list(map(str, predicted)),
            }
        )
    squares = distances(archive)
    return {
        "order": NAMES,
        "scales": SCALES,
        "matrix": matrix.tolist(),
        "determinant": int(det),
        "maximum_gain": str(error),
        "trials": controls,
        "squared_over_b2": squares.tolist(),
        **charts(squares),
    }
