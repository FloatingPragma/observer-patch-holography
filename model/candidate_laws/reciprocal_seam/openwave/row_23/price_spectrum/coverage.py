"""An exact check of the visible dimension and appointment rank."""

import numpy as np

from ...row_29.forced_step.forced_step import archive, sphere_chart
from .design import PAIRS, READ, WAITS

PRIME = 1000003


def rank_mod(rows):
    """Use a nonzero minor modulo a prime to certify a lower bound over Q."""
    m = np.array(rows, dtype=np.int64) % PRIME
    pos = 0
    for col in range(m.shape[1]):
        pivots = np.flatnonzero(m[pos:, col])
        if not len(pivots):
            continue
        m[[pos, pos + pivots[0]]] = m[[pos + pivots[0], pos]]
        m[pos] = m[pos] * pow(int(m[pos, col]), -1, PRIME) % PRIME
        m[pos + 1 :] = (m[pos + 1 :] - np.outer(m[pos + 1 :, col], m[pos])) % PRIME
        pos += 1
    return pos


def calibrate():
    chart = sphere_chart("level1", "c2", *archive(1))
    seams = [chart.index[s] for s in (*PAIRS, READ)]
    assert seams == [4, 19, 38, 82]
    C = np.zeros((105, 27), dtype=np.int64)
    for j, col in enumerate(chart.curl):
        for i, s in col.items():
            C[i, j] = s
    assert rank_mod(C) == 26 and not np.any(C.sum(1))
    inv = [
        int(a.denominator) * pow(int(a.numerator), -1, PRIME) % PRIME
        for a in chart.areas
    ]
    M = np.diag(inv) @ (C.T @ C) % PRIME
    ranks = []
    for index in seams:
        seq = [C[index]]
        for _ in range(25):
            seq.append(seq[-1] @ M % PRIME)
        ranks.append(rank_mod(seq))
    assert ranks == [26] * 4
    # Each observation acts on two arbitrary initial face columns plus one offset.
    T = (2 * np.eye(27, dtype=np.int64) - pow(9, -1, PRIME) * M) % PRIME
    prev = np.stack((C[seams[-1]], np.zeros(27, dtype=np.int64)))
    cur = prev[::-1].copy()
    rows = []
    for n in range(1, max(WAITS) + 1):
        if n in WAITS:
            rows.append(np.r_[1, cur.ravel()])
        prev, cur = cur, (cur @ T - prev) % PRIME
    rank = rank_mod(rows)
    assert rank == 53
    return (
        C,
        chart.areas,
        seams,
        dict(modulus=PRIME, cyclic=ranks, appointment_rank=rank),
    )
