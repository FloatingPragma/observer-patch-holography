"""Filter possible compact final charge changes by exact modular projection."""

from itertools import combinations
from math import comb

import numpy as np

P = 1000003


def signatures(owners, incidence, stars):
    # If L t = delta over the reals then delta must satisfy all the
    # same modular left constraints when L has full column rank mod P.
    # A pivot minor solves for t with denominator prime to P.
    lap = incidence * incidence.T
    ids = [i for i, a in enumerate(owners) if a in stars]
    m = np.array(lap[ids, :], dtype=np.int64) % P
    for k, j in enumerate(ids):
        i = next(i for i in range(k, len(ids)) if m[i, j])
        m[[i, k]] = m[[k, i]]
        m[k] = m[k] * pow(int(m[k, j]), -1, P) % P
        col = m[:, j, None].copy()
        col[k] = 0
        m = (m - col * m[k]) % P
    assert np.array_equal(m[:, ids], np.eye(len(ids)))
    # Two fixed combinations suffice as a rejection filter. Any surviving
    # entry still requires an exact witness on the real graph.
    h = np.array([[pow(x, i, P) for x in (107, 109)] for i in range(len(owners))])
    h[ids] = (h[ids] - m @ h) % P
    assert not np.any(np.array(lap[ids, :], dtype=np.int64) @ h % P)
    return h


def classify(owners, q, h):
    # One lower leaves A. Every other negative stays. k colour positions
    # turn over, and the destination is initially neutral or one donor.
    a = owners.index(664)
    assert q[664] == -3
    colors = [i for i, v in enumerate(owners) if q[v] == 1]
    neutral = [i for i, v in enumerate(owners) if q[v] == 0]
    hits, totals = [], []
    for k in range(4):
        send = np.array(list(combinations(colors, k)), dtype=int)
        receive = np.array(list(combinations(neutral + [a], k)), dtype=int)
        # Count each final charge pattern once. A neutral destination
        # cannot simultaneously become a colour. A donor destination can
        # be paired with any k recipients.
        totals.append(
            len(send) * (len(neutral) * comb(len(neutral), k) + k * len(receive))
        )
        packed = (h[receive].sum(axis=1) % P) @ [1, P]
        order = packed.argsort()
        ordered = packed[order]
        origin = h[send].sum(axis=1) - 3 * h[a]
        for b in colors + neutral:
            eligible = (
                np.flatnonzero((send == b).any(axis=1))
                if b in colors
                else np.arange(len(send))
            )
            # Matching requires sum(h_recv) = sum(h_send) + 3(h_b-h_a).
            keys = ((origin[eligible] + 3 * h[b]) % P) @ [1, P]
            lo, hi = (
                np.searchsorted(ordered, keys),
                np.searchsorted(ordered, keys, side="right"),
            )
            for i in np.flatnonzero(lo < hi):
                for j in order[lo[i] : hi[i]]:
                    if b not in receive[j]:
                        hits.append(
                            [
                                owners[b],
                                [owners[t] for t in send[eligible[i]]],
                                [owners[t] for t in receive[j]],
                            ]
                        )
    return dict(
        colours=len(colors), neutral=len(neutral), checked=totals, retained=hits
    )
