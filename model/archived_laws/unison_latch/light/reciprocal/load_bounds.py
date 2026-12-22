"""Recover the least and greatest joint openings allowed by observed transfers.

For initial integer load x_i, the load at any comparison is x_i plus the
cumulative signed transfers b_i at that home. A contact conserves the sum.
Its two outgoing loads must differ by 0 or by the sign of the offer
difference, lower address first. Conversely, those two possibilities,
integrality and conservation force exactly the prescribed split by parity.

Thus every observation gives two inequalities x_i <= x_j + c. Every
intermediate load gives a box bound. Propagation only removes impossible
values. Each nontrivial step shrinks an integer box initially in [0,2]^n,
so it terminates or detects an empty interval. At termination each inequality
holds separately for the whole low vector and for the whole high vector.
Both are therefore feasible, and all other openings lie between them.
An arbitrary mixture of their coordinates need not be feasible.
"""

import numpy as np

from ....unison_reply import front


def solve(mesh, lab, signs, gains):
    """Use the given visit order, with no further priority or stopping tests.

    The two edge arrays are in mesh.pair order for each write. A positive
    sign gives an odd spare unit to the lower address. A positive gain means
    that address receives a unit. Return two integer arrays in home order.
    """
    lab, signs, gains = map(np.asarray, (lab, signs, gains))
    n = mesh.n
    m = len(mesh.pair)
    if lab.ndim != 3 or lab.shape[1:] != (n, 3) or lab.dtype.kind not in "iu":
        raise ValueError("expected three integer visits per home per write")
    if signs.shape != (len(lab), m) or gains.shape != signs.shape:
        raise ValueError("expected one sign and gain per contact")
    if signs.dtype.kind not in "iuf" or not np.isin(signs, (-1, 1)).all():
        raise ValueError("sign must be -1 or 1")
    if gains.dtype.kind not in "iuf" or not np.isin(gains, (-1, 0, 1)).all():
        raise ValueError("impossible transfer")
    if np.any(lab < 0) or np.any(lab >= n):
        raise ValueError("invalid visiting address")

    index = {tuple(pair): e for e, pair in enumerate(mesh.pair)}
    offset = [0] * n
    low, high = [0] * n, [2] * n
    limits = {}
    for w, visits in enumerate(lab):
        seen = set()
        for i, j in front._contacts(visits):
            if (i, j) not in index or (i, j) in seen:
                raise ValueError("unexpected or repeated appointment")
            seen.add((i, j))
            e = index[i, j]
            s, f = int(signs[w, e]), int(gains[w, e])
            offset[i] += f
            offset[j] -= f
            for a, b, direction in ((i, j, s), (j, i, -s)):
                low[a] = max(low[a], -offset[a])
                high[a] = min(high[a], 2 - offset[a])
                c = offset[b] - offset[a] + max(0, direction)
                limits[a, b] = min(c, limits.get((a, b), c))
        if len(seen) != m:
            raise ValueError("missing appointment")

    while True:
        if any(a > b for a, b in zip(low, high, strict=True)):
            raise ValueError("no compatible opening")
        changed = False
        for (i, j), c in limits.items():
            if low[i] > low[j] + c:
                low[j] = low[i] - c
                changed = True
            if high[i] > high[j] + c:
                high[i] = high[j] + c
                changed = True
        if not changed:
            return np.array(low), np.array(high)
