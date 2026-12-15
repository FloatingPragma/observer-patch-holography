"""Independent held-out local and occupied transfer checks."""

from math import log, sqrt

import numpy as np
from scipy.linalg import block_diag, expm

from ..charged_words.words import group
from ..flux_turns import turns
from ..turn_pairs import many, wires
from . import cable, frequency, visit


def detectors(f, t):
    x, _ = visit.prepare(f)
    columns = np.linalg.matrix_power(visit.advance(f), t) @ visit.launch(f)
    ports = np.kron(np.eye(6), x.conj())
    p = abs(ports @ columns)**2
    rates = np.stack((p[:, :-1].sum(axis=1), p.sum(axis=1)))[:, [0, 2, 4, 1, 3, 5]]
    if np.min(rates) < -1e-10 or np.max(rates) > 1+1e-10:
        raise ValueError("Invalid occupied reader")
    return np.clip(rates, 0., 1.)


def sample(plan, trials=2_000_000, seed=853, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    rates = len(frequency.FIELDS)*len(frequency.LOCS)*12
    error = sqrt(log(2*rates/risk)/(2*trials))+1e-8
    rows = []
    for f, target in zip(frequency.FIELDS, plan, strict=True):
        if f != target["field"]:
            raise ValueError("Wrong launch")
        for t, goal in zip(frequency.LOCS, target["rows"], strict=True):
            if t != goal["t"]:
                raise ValueError("Wrong local wait")
            p = detectors(f, t)
            k = rng.binomial(trials, p)
            drift = float(np.max(abs(k/trials-goal["rates"])))
            if drift > error+goal["error"]:
                raise ValueError("Failed the arrival comparison")
            rows.append(dict(field=f, t=t, rates=p.tolist(), hits=k.tolist(), drift=drift))
    return dict(trials=trials, seed=seed, rates=rates, error=error, risk=risk, rows=rows)


def routing(k, permutation, ports):
    """Use physical fork interchanges to implement a permutation of six occupied seats."""
    n = len(permutation)
    switch = wires.interchange(turns.sparse() if ports is None else ports)
    names = list(range(n))
    subsets = many.basis(n, k)
    u = np.eye(len(subsets))
    for j in range(n):
        while names[j] != permutation[j]:
            i = names.index(permutation[j])-1
            step = np.zeros_like(u)
            for col, word in enumerate(subsets):
                x = [int(a in word) for a in range(n)]
                before = 2*x[i]+x[i+1]
                x[i], x[i+1] = x[i+1], x[i]
                row = subsets.index(tuple(np.flatnonzero(x)))
                step[row, col] = switch[2*x[i]+x[i+1], before]
            u = step @ u
            names[i], names[i+1] = names[i+1], names[i]
    return u


def occupied(f=0, t=37):
    """Compress only for the explicit many-word check. The observations use all inputs."""
    x, _ = visit.prepare(f)
    sub = np.kron(np.eye(6), x[:, None])
    tick, _, roll, _ = visit.steps(f)
    one = sub.conj().T @ tick @ sub
    turn = np.diag(-np.angle(np.diag(one)))
    leak = float(np.linalg.norm(tick @ sub-sub @ one))
    move = np.argmax(abs(sub.conj().T @ roll @ sub), axis=1)
    w = visit.advance(f)
    first = np.linalg.matrix_power(sub.conj().T @ w @ sub, t)
    mixer = block_diag(*([cable.arm(4).hamiltonian]*3))
    records = []
    for ids in ((1, 3, 5), (0, 1, 3, 5)):
        k = len(ids)
        v = np.eye(6)[:, ids]
        target = abs(many.minors(first @ v))**2
        a = expm(-1j*many.lift(turn, k))
        b = expm(-1j*many.lift(mixer, k))
        reports = []
        for ports in (None, (group().unit,)*3):
            slide = routing(k, move, ports)
            cycle = np.linalg.matrix_power(b, 3) @ slide @ b @ a
            p = abs(np.linalg.matrix_power(cycle, t) @ many.minors(v))**2
            reports.append(dict(probabilities=p.tolist(), distance=float(sum(abs(target-p))/2)))
        records.append(dict(words=many.basis(6, k), predicted=target.tolist(),
                            fork=reports[0], idle=reports[1]))
    return dict(field=f, t=t, leakage=leak, reports=records)
