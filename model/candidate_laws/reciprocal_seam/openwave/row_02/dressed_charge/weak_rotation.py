"""Turn one measured current by a coherent sum of actual fifth turns at A."""

from functools import cache
import json
from math import log, sqrt

import numpy as np

from . import weak_inventory as inv

rail, cur = inv.rail, inv.c.moment.cur
SEED = 79044661258237
# Phase in eighths of a cycle on the location of D before either rail is loaded.
PLATE = np.array([0, -2, 0, -3, -3, 0, -4, 0, 0, 0, 3, 3])
REFERENCE = {"low": ((-3, -1, 4), (4, -2, 3)), "high": ((4, -1, -3), (3, 2, 3))}
PAULI = np.array([rail.X, -1j*rail.Z@rail.X, rail.Z])


@cache
def chart():
    """Positive 72-degree permutations and one path to every proper turn."""
    group = cur.ob.marker.geometry()[1][::2]
    index = {tuple(cur.ob.lift(g)): g for g in group}
    turns = np.array([index[tuple(p)] for p in cur.ob.axes()])
    paths = {tuple(range(12)): ()}
    queue = list(paths)
    for p in queue:
        for i, t in enumerate(turns):
            end = tuple(t[list(p)])
            if end not in paths:
                paths[end] = (*paths[p], i)
                queue.append(end)
    assert len(paths) == 60
    return turns, paths


@cache
def chamber(line):
    if line == "low":
        q = inv.next_line()
    elif line == "high":
        b = np.repeat(inv.c.line_basis(1)/sqrt(8), 8, axis=0)
        q = np.column_stack([sqrt(4/7)*(b+b[inv.SWAP]), sqrt(4/9)*(b-b[inv.SWAP])])
    else:
        raise ValueError("Unknown line")
    turns = []
    for p in chart()[0]:
        moved = inv.move(p).T@q
        u = q.T@moved
        np.testing.assert_allclose(q@u, moved, rtol=0, atol=1e-12)
        turns.append(u)
    return q, np.array(turns)


def weights(fast=False, reverse=False):
    """Probabilities of the five paths. No phase on any addressed word."""
    r = sqrt(5)
    if fast:
        p = np.array([10-2*r, 0, 2*r, 5-r, 5+r])/20
    else:
        p = np.array([8, 2*r-2, 3-r, 3+r, 8-2*r])/20
    return 2/5-p if reverse else p


def motion(u, p):
    """Unitary on address and chamber. Return every component of a clean input."""
    a = np.kron(np.sqrt(p)[:, None], np.eye(len(u)))
    step = np.zeros((len(a), len(a)))
    for j in range(5):
        block = slice(j*len(u), (j+1)*len(u))
        step[block, block] = np.linalg.matrix_power(u, j)
    reflect = 2*a@a.T-np.eye(len(a))
    pair = step@reflect@step.T@reflect
    out = pair@pair@step@a
    return a.T@out, out-a@(a.T@out)


@cache
def turns(line, mode="slow"):
    _, bare = chamber(line)
    if mode == "plain":
        return bare
    if mode not in ("slow", "fast", "reversed", "parked"):
        raise ValueError("Unknown probe")
    p = weights(mode == "fast", mode == "reversed")
    operators = []
    for u in bare:
        v, dirty = motion(np.eye(len(u)) if mode == "parked" else u, p)
        assert np.linalg.norm(dirty) < 1e-11
        operators.append(v)
    return np.array(operators)


def product(turns, path):
    op = np.eye(turns.shape[-1])
    for i in path:
        op = turns[i]@op
    return op


def order(line, mode):
    """Bright probability for the first commuting pair of distinct half turns."""
    paths = chart()[1]
    halves = [np.array(p) for p in paths if cur.ob.character(np.array(p)) == 0]
    a, b = next((p, q) for p in halves for q in halves if not np.array_equal(p, q)
                and np.array_equal(p[q], q[p]))
    u, v = (product(turns(line, mode), paths[tuple(p)]) for p in (a, b))
    bright = float(np.linalg.norm(u@v+v@u)**2/(4*len(u)))
    assert 0 <= bright <= 1+1e-12
    return round(bright, 12)


def delivery(line, plate=True):
    """No measurement of either the rail or the negative slot on the blank."""
    a, b = np.split(inv.source(not plate and line == "low"), 2, axis=1)
    source = (a+sqrt(5)*b)/(3*sqrt(3840))
    if plate:
        source = source*np.exp(.25j*np.pi*PLATE[inv.WORDS[:, 4, None]])
    return chamber(line)[0].T@source


def pointers(line, mode="slow"):
    """Interfere opposite turns after a uniformly random bare reorientation."""
    v = turns(line, "slow" if mode == "fixed" else mode)
    squared = v@v
    read = (squared.transpose(0, 2, 1)-squared)/(2j)
    out = np.zeros_like(read[:2])
    for p, path in chart()[1].items():
        # Gain changes in the probe leave the preceding reorientation intact.
        u = product(turns(line, "plain"), path)
        settings = [0, 1] if mode == "fixed" else list(p[:2])
        out += u.T@read[settings]@u
    return out/60


def probabilities(line, mode="slow", copied=False, plate=True):
    m = delivery(line, plate)
    norm = np.vdot(m, m).real
    ref = np.array(REFERENCE[line])
    ref = np.einsum("ij,jkl->ikl", ref/np.linalg.norm(ref, axis=1)[:, None], PAULI)
    if copied:
        ref *= np.eye(2)
    result = np.empty((2, 2, 2, 2))
    for i, r in enumerate(ref):
        for j, a in enumerate(pointers(line, mode)):
            for x in range(2):
                for y in range(2):
                    effect = (np.eye(len(a))+(-1)**y*a)/2
                    left = (np.eye(2)+(-1)**x*r.T)/2
                    result[i, j, x, y] = np.vdot(m, effect@m@left).real/norm
    assert result.min() >= 0
    np.testing.assert_allclose(result.sum(axis=(2, 3)), 1, atol=1e-13)
    return result


def bank(rng, mode="slow", copied=False):
    # Both prices tested on the same incoming population, before choosing axes.
    rates = [np.linalg.norm(delivery(line))**2/2 for line in REFERENCE]
    clear = rail.preparation()[0]
    blocked, refused, *paid = rng.multinomial(rail.TRIALS, [1-clear, clear-sum(rates), *rates])
    result = dict(blocked=int(blocked), refused=int(refused))
    for n, line in zip(paid, REFERENCE, strict=True):
        p = probabilities(line, mode, copied)
        counts = rng.multinomial(n, p.ravel()/4).reshape(p.shape)
        totals = counts.sum(axis=(2, 3))
        means = 2*np.trace(counts, axis1=2, axis2=3)/totals-1
        radius = np.sqrt(2*log(128/.01)/totals).sum()+1e-9
        result[line] = dict(paid=int(n), counts=counts.tolist(),
                            score=rail.bracket(means.sum()-2*means[1, 1], radius))
    return result


def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    rail.routes("00")
    rng = np.random.default_rng(SEED)
    controls = ("slow", "fast", "plain", "reversed", "parked")
    return dict(seed=SEED, trials=rail.TRIALS, source=inv.c.delivery(),
                order_bright={mode: [order(line, mode) for line in REFERENCE] for mode in controls},
                copied=bank(rng, copied=True), **{mode: bank(rng, mode) for mode in controls},
                fixed=bank(rng, "fixed"))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
