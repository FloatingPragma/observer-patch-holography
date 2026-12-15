"""Check the full source subspace and bill the outer rotations on both arms."""

from itertools import combinations
from math import log, sqrt

import numpy as np
from scipy.linalg import block_diag

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..electric_source import source as service
from ..open_guide import balance
from . import plan, source


def spectators(arm):
    """Two remaining lowers occupy the four modes orthogonal to the two even inputs."""
    v = np.eye(6)
    cols = np.column_stack(((v[:, 0]-v[:, 4])/sqrt(2), (v[:, 1]-v[:, 5])/sqrt(2),
                            v[:, 2], v[:, 3]))
    return np.column_stack([np.linalg.det(cols[:, sub][arm.book.indices])
                            for sub in combinations(range(4), 2)])


def reduction(pair, n):
    vacuum, occupied, idle = [], [], []
    for arm, modes in zip(pair.arms, pair.modes, strict=True):
        x = spectators(arm[0])
        vacuum.append(x)
        occupied.append([v @ x for v in modes])
        idle.append(x.T @ (arm[0].generator(0) @ x))
    no = np.kron(*vacuum)
    on = np.column_stack([np.kron(a, b) for a in occupied[0] for b in occupied[1]])
    v = block_diag(no, on)
    rest = np.kron(idle[0], np.eye(6))+np.kron(np.eye(6), idle[1])
    h = service.operator(n, service.LINKS, (0, 0), (1, 1))
    w = service.words()
    selected = [0]+[w.index((5, *row)) for row in service.ARMS]
    k = h[np.ix_(selected, selected)]
    target = np.kron(k, np.eye(36))+np.kron(np.eye(5), rest)
    error = pair.generator(n) @ v-v @ target
    return dict(columns=v.shape[1], isometry=float(np.linalg.norm(v.T@v-np.eye(len(target)))),
                initial=float(np.linalg.norm(v @ (v.T @ pair.initial)-pair.initial)),
                residual=float(np.linalg.norm(error)))


def probabilities(arm, x):
    """Trace out the remote observer before evaluating the ten switch probes."""
    p, vectors = np.linalg.eigh(x @ x.conj().T)
    return sum(max(0., w)*balance.probes(arm.book, y) for w, y in zip(p, vectors.T, strict=True))


def switch(arm, x, rng, cal, count):
    y = source.rotate(arm) @ x
    h = arm.generator(0)
    cost = float((np.vdot(y, h @ y)-np.vdot(x, h @ x)).real)
    p = np.array([probabilities(arm, u) for u in (x, y)])
    z = ((p[1, :, 0]-p[1, :, 1])-(p[0, :, 0]-p[0, :, 1]))
    if abs(z @ balance.weights(0, RATE, 9/PHASE_DENOMINATOR)-cost) > 1e-10:
        raise ValueError("Switch meters omit a term")
    hits = np.array([[rng.multinomial(plan.TRIALS, v/sum(v)) for v in row] for row in p])
    s = (hits[:, :, 0]-hits[:, :, 1])/plan.TRIALS
    widths = []
    for g in cal["gain"]:
        for unit in cal["unit"]:
            w = balance.weights(0, g, 9*unit)
            value = (s[1]-s[0]) @ w
            w[6:] *= 2
            eps = sqrt(log(2*count/.01)*(w @ w)/plan.TRIALS)+1e-8
            widths.extend([value-eps, value+eps])
    return dict(counts=hits.tolist(), estimate=(min(widths), max(widths)), direct=cost)


def sample(report):
    pair = source.Pair()
    rng = np.random.default_rng(1223)
    count = 4*len(report["rows"])
    rows = []
    for r in report["rows"]:
        blank, emitted = pair.launch(r["load"], even=r["even"])
        for side, arm in enumerate(pair.arms):
            banks = []
            for device, x in zip(arm, (blank, emitted), strict=True):
                z = x.T if side else x
                banks.append(switch(device, z/np.linalg.norm(z), rng, report["calibration"], count))
            rows.append(dict(side=side, load=r["load"], even=r["even"], banks=banks))
    return dict(seed=1223, count=count, trials=plan.TRIALS, rows=rows)
