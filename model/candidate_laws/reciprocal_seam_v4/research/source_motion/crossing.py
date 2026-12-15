"""Spatial chart actions and an exchange coincidence on the same release."""

from math import log, sqrt

import numpy as np
from scipy.linalg import expm
from scipy.sparse.linalg import expm_multiply

from ..charged_words.words import group
from ..chart_links import graph, source
from ..flux_turns import turns
from . import guide, physical

COUNT = 6


def axes():
    return [1j*graph.generator(i, left=True) for i in turns.axes()]


def projections():
    frame, plan = source.prepare()
    spin, transverse, _ = axes()
    p = (frame+spin @ frame)/2
    yield_rate = float(np.linalg.norm(p)**2)
    a = p/sqrt(yield_rate)
    b = transverse @ a
    return np.column_stack((a, b)), yield_rate, plan


def chart():
    basis, weight, plan = projections()
    w = group()
    actions = [graph.generator(j, left=True) @ basis for j in range(len(w.table))]
    reduced = [basis.conj().T @ v for v in actions]
    residual = max(np.linalg.norm(v-basis @ r) for v, r in zip(actions, reduced, strict=True))
    sigma = [basis.conj().T @ s @ basis for s in axes()]
    turn = np.linalg.norm(reduced[w.central]+np.eye(2))
    clifford = max(np.linalg.norm(a @ b+b @ a-2*(i == j)*np.eye(2))
                   for i, a in enumerate(sigma) for j, b in enumerate(sigma))
    return dict(preparation=plan, positive=weight, leakage=float(residual), turn=float(turn),
                axes=float(clifford), actions=len(actions))


def arrive(f):
    """Propagate the incoming spin and measure on all three frame axes."""
    x = guide.prepare(f)[0]
    start = np.zeros(4*guide.SIZE)
    psi = source.prepare()[0]
    s = axes()
    out = []
    for axis in s:
        for hand in (1, -1):
            # A local charge starts on receiver 1. Read the A home at receiver 0.
            column = start.astype(complex)
            column[2:4] = x
            moved = expm(-1j*COUNT*guide.release(f, hand=hand)) @ column
            projection = (psi+hand*axis @ psi)/2
            y = moved[0]*projection
            rate = float(np.vdot(y, y).real)
            if rate <= 1e-10:
                raise ValueError("Missing signal")
            y /= sqrt(rate)
            full = graph.generator(group().central, left=True) @ y
            out.append(dict(hand=hand, signal=rate,
                            axes=[float(np.vdot(y, a @ y).real) for a in s],
                            return_port=float(np.linalg.norm(y+full)**2/4),
                            fork=source.crossing(y, y), ordinary=source.crossing(y, y, idle=True)))
    return out


def detectors(f, starts, *, graded=True):
    """Two home counters at 0 and 2. Include every unobserved terminal and conjugate."""
    n = len(starts)
    words, rank, _ = physical.basis(4, n)
    orbital, _ = guide.prepare(f)
    x = np.zeros(len(words), complex)
    if n == 0:
        x[rank[0]] = 1.
    elif n == 1:
        x[rank[1 << (2*starts[0]+np.arange(2))]] = orbital
    elif tuple(starts) == (1, 3):
        for j in (0, 1):
            for k in (0, 1):
                x[rank[(1 << (2+j))+(1 << (6+k))]] = orbital[j]*orbital[k]
    else:
        raise ValueError("Unexpected launch addresses")
    h = physical.operator(f, 4, n, graded=graded)
    y = expm_multiply(-1j*COUNT*h, x)
    code = (words & 1)+2*((words >> 4) & 1)
    rates = np.bincount(code, weights=abs(y)**2, minlength=4)
    if abs(sum(rates)-1) > 1e-10:
        raise ValueError("Lost occupation pattern")
    return rates


def coincidence(f, trials=4_000_000, seed=997):
    x = guide.prepare(f)[0]
    u = expm(-1j*COUNT*guide.release(f))[:8, :8]
    ports = (u @ np.kron(np.eye(4), x[:, None]))[[0, 4]][:, [1, 3]]
    a, b = ports[0, 0]*ports[1, 1], ports[0, 1]*ports[1, 0]
    settings = ((), (1,), (3,), (1, 3))
    rng = np.random.default_rng(seed)
    rates = np.array([detectors(f, sites) for sites in settings])
    altered = np.array([detectors(f, sites, graded=False) for sites in settings])
    hits = np.array([rng.multinomial(trials, p) for p in rates])
    error = 4*sqrt(log(2*8/.01)/(2*trials))+1e-9
    signs = np.array([1., -1., -1., 1.])
    value = float(signs @ hits[:, -1]/trials)
    return dict(field=f, count=COUNT, trials=trials, seed=seed, rates=rates.tolist(),
                hits=hits.tolist(), measured=(value-error, value+error),
                aligned=float(abs(a-b)**2), distinct=float(abs(a)**2+abs(b)**2),
                constructive=float(abs(a+b)**2), complete=float(signs @ rates[:, -1]),
                altered=float(signs @ altered[:, -1]), altered_rates=altered.tolist())
