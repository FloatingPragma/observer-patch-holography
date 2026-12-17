"""Retain every signed field consistent with two local visit series at one leaf."""

from functools import lru_cache
from itertools import product

import numpy as np
from flint import acb, arb, ctx

from ..echo.solve import calendar, paths, window

SENDER = 1104
CONTRASTS = (3, 4)
GUARD = 1e-10
MAX_VISITS = 16


@lru_cache
def table(j):
    """Rounded gates with checked entry errors. The two columns are parent, child."""
    assert j in CONTRASTS
    half = 14 * 48
    factors = np.zeros(2 * half + 1, dtype=complex)
    gates = np.zeros((9, 3), dtype=complex)
    numerators = np.zeros(9, dtype=np.int32)

    def rounded(z):
        x = complex(z)
        assert abs(z - acb(x.real, x.imag)) < arb("1e-15")
        return x

    with ctx.workprec(144):
        for n in range(-half, half + 1):
            factors[n + half] = rounded(acb(0, -arb(n) / 108).exp())
        g = arb.pi() / 4
        for e in range(-4, 5):
            n = j * (2 * e + j)
            numerators[e + 4] = n
            d = arb(n) / 216
            w = (g * g + d * d).sqrt()
            a = acb(0, -g - d).exp()
            b = acb(0, w.sin() / w)
            gates[e + 4] = [
                rounded(a * (w.cos() + b * d)),
                rounded(a * (w.cos() - b * d)),
                rounded(a * b * g),
            ]
    return half, factors, numerators, gates


def panel(reg, h):
    slots, period = calendar(reg, h)
    children, first, depth = paths(reg, h, SENDER)
    origin = reg["sites"].index(SENDER)
    start = min(u for u in first.values() if u)
    layers = [[] for _ in range(period)]
    branches = []
    levels = {}
    for x, row in children.items():
        for _, y, k, sign in row:
            i, b = map(reg["sites"].index, [x, y])
            branches.append((i, b, k, sign))
            layers[slots[k] - 1].append((i, b, k))
            levels[k] = depth[x]
    assert max(levels.values()) < 8 and len(branches) == 14
    return origin, start, layers, branches, levels


def returns(plan, fields, j, visit):
    """Local terminal probabilities for a batch of profiles, starting at visit one."""
    root, start, layers, branches, _ = plan
    assert 1 <= visit <= MAX_VISITS
    half, factors, numerators, gates = table(j)
    n = len(branches) + 1
    levels = np.zeros((n, len(fields)), dtype=np.int32)
    matrices = {}
    for x, y, k, sign in branches:
        idx = 4 + fields[:, k] * sign
        levels[y] = levels[x] + numerators[idx]
        matrices[k] = gates[idx].T
    phase = factors[levels + half]
    v = np.zeros_like(phase)
    v[root] = 1
    for t in range(start + (visit - 1) * len(layers)):
        new = phase * v
        for x, y, k in layers[t % len(layers)]:
            pp, cc, pc = matrices[k]
            new[x] = phase[x] * (pp * v[x] + pc * v[y])
            new[y] = phase[x] * (pc * v[x] + cc * v[y])
        v = new
    return v[root].real ** 2 + v[root].imag ** 2


def infer(reg, counts, limit=8, contrasts=CONTRASTS):
    """Induct on the furthest contact that can change the recorded probability."""
    plans = [panel(reg, h) for h in range(2)]
    n = len(reg["order"])
    assert n == 16 and len(reg["sites"]) == 15
    known = set()
    survivors = np.zeros((1, n), dtype=np.int16)
    log = []
    for visit in range(1, limit + 1):
        cones = [{k for k, r in p[-1].items() if r < visit} for p in plans]
        for h in sorted(range(2), key=lambda i: len(cones[i] - known)):
            fresh = sorted(cones[h] - known)
            known.update(fresh)
            before = len(survivors) * 9 ** len(fresh)
            if before > 1_000_000:
                raise ArithmeticError("panel too large to score exhaustively")
            if fresh:
                fill = np.array(list(product(range(-4, 5), repeat=len(fresh))))
                survivors = np.repeat(survivors, len(fill), axis=0)
                survivors[:, fresh] = np.tile(fill, (before // len(fill), 1))
            left = []
            for j in contrasts:
                i = CONTRASTS.index(j)
                lo, hi = window(counts[h][i][visit - 1], reg["shots"])
                r = returns(plans[h], survivors, j, visit)
                survivors = survivors[(r >= lo - GUARD) & (r <= hi + GUARD)]
                left.append(len(survivors))
                if not len(survivors):
                    raise ValueError(("incompatible", h, j, visit))
            log.append([visit, h, fresh, before, left])
    assert len(known) == n
    return {"fields": survivors.tolist(), "log": log}
