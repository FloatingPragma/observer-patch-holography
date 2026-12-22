"""Infer the invariant only from signed work, durations and port rotations."""

import numpy as np
from ..unison_tally.meters import require
from ..unison_counterflow.node import Band, obs, E
from ..unison_counterflow.predict import agree, timely


def one(d, sign, whole=False):
    t = Band(1) if whole else obs(d[1])
    x = obs(d[2] * sign)
    left, right = sign * obs(d[14]), sign * obs(d[15])
    signs = [
        q for q in (-1, 0, 1) if abs(left.mid() - right.mid() - q * x.mid()) <= 3 * E
    ]
    require(len(signs) == 1 and signs[0] != 0, "charge")
    q = signs[0]
    return (
        (x / t, q * t * (left + right) / 2, t),
        q,
        (t * t - x * x).root(),
        obs(d[4]) - obs(d[5]),
        obs(d[4]) + obs(d[5]),
    )


def upper(a):
    return max(abs(a.l), abs(a.h))


def orient(s):
    return np.array([1, s, s])


def solve(rows):
    # The midpoint inverse is a preconditioner. Only interval residuals
    # and a strict bound on the row sums are used to enclose a solution.
    a = np.array([v[:4] for v in rows], dtype=object)
    b = np.array([v[4] for v in rows], dtype=object)
    mid = np.vectorize(lambda v: v.mid())
    try:
        inv = np.linalg.inv(mid(a))
    except np.linalg.LinAlgError:
        return
    if not np.all(np.isfinite(inv)) or abs(inv).max() > 1.0e5:
        return
    approx = inv @ mid(b)
    gap = np.eye(4) - inv @ a
    lhs = [sum(Band(upper(v)) for v in line).h for line in gap]
    if max(lhs) >= 0.8:
        return
    delta = inv @ (b - a @ approx)
    mag = Band(max(upper(v) for v in delta)) / (Band(1) - max(lhs)) + 1.0e-11
    return np.array(
        [
            obs(y, (mag * e + upper(v) + 1.0e-11).h)
            for y, v, e in zip(approx, delta, lhs)
        ],
        dtype=object,
    )


def decode(sequence):
    # One equation per service plus the second at the first crossing.
    # Four services without a crossing dispense with fine timing.
    hold = next((k for k, d in enumerate(sequence) if len(d[2]) > 1), None)
    if hold is None and len(sequence) != 4:
        return
    I = np.eye(3, dtype=object)
    shift = np.array([Band(0) for _ in range(3)])
    credit = Band(0)
    eq = []
    qs = set()
    for k, (R, sign, legs, _, _) in enumerate(sequence):
        I = R @ I
        shift = R @ shift
        for n, ((v, w, t), q, _, _, _) in enumerate(legs):
            qs.add(q)
            if n == 0 or k == hold:
                eq.append([-v, *I[2], -w * (1 - v * v) / 2 + v * credit - shift[2]])
            credit += v * w
            shift[2] += w
        I = orient(sign)[:, None] * I
        shift = orient(sign) * shift
    require(len(qs) == 1, "sign")
    require(len(eq) == 4, "exposure")
    return solve(eq)


def honest(v, lo):
    return v.l >= lo or v.h <= -lo


def charge_and_clock(z, seq):
    E0, *p = z
    p = np.array(p)
    m2 = E0 * E0 - p @ p
    if m2.h < 0:
        return None
    mu = m2.root()
    if mu.l <= 0 or mu.width() > 0.02:
        return None
    ok = True
    rejected = 0
    misses = 0
    for R, sign, legs, before, after in seq:
        ok = (
            ok
            and agree(E0, before[11])
            and all(agree(v, val) for v, val in zip(p, before[[6, 7, 16]]))
        )
        p = R @ p
        transverse = m2 + p[0] * p[0] + p[1] * p[1]
        radius = transverse.root()
        if radius.l <= 0:
            return None
        exposure = Band(0)
        clock = Band(0)
        for (v, w, t), q, length, vis, total in legs:
            ok = ok and (p[2] - v * E0 + (1 - v * v) * w / 2).admits(0)
            exposure += length
            clock += vis / 2
            E0 += v * w
            p[2] += w
        p = p * orient(sign)
        ok = (
            ok
            and agree(E0, after[11])
            and all(agree(v, val) for v, val in zip(p, after[[6, 7, 16]]))
        )
        phase = complex(after[12], after[13]) * complex(before[12], -before[13])
        ok = ok and timely(m2 * exposure / (2 * radius), phase)
        rejected += int(not timely(mu * exposure / 2, phase))
        misses += int(not timely(clock, phase))
    return mu, ok, rejected, misses
