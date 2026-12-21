"""Second decoder. Use opposite words, serial loads and block eigensystems."""

import math

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import connection as c
from ...unison_weave.law import setup
from .apparatus import apparatus
from .signal import CUT, MARKS, probabilities


def contacts(info, tape):
    mesh = c.Mesh(info)
    peers, order, idx, port = setup(info)
    raw = sphere._codes(info).astype(int).reshape(320, -1, 3)
    upper = np.array([raw[j, :, peers[j].index(i)] for i, j in mesh.ends]).T
    total = upper//27 + upper//9 % 3
    np.testing.assert_array_equal((total+(tape['hi'] > tape['lo']))//2, upper//3 % 3)
    return mesh, port, upper//27-upper//3 % 3, total[0], raw, order, idx


def fields(mesh, port, first, gains):
    z = np.expm1(first[:, None, None]*(.5j*np.sqrt(c.S)))
    u = np.eye(5)+z*ports.P[port]+z.conj()*ports.Q[port]
    e = np.zeros_like(u)
    loops, central = [], []
    for row in gains:
        y, grad = mesh.evaluate(u)
        loops.append(c.channels(y))
        central.append(c.central(e))
        u, e = mesh.step(u, e, row, grad)
    loops.append(c.channels(mesh.loops(u)))
    central.append(c.central(e))
    return np.array(loops), np.array(central)


def clocks(info, tape, meters):
    mesh, port, gain, *_ = contacts(info, tape)
    first = tape['lo'][0]-tape['hi'][0]
    zero = gain[:3].copy()
    zero[2] = 0
    early, late = fields(mesh, port, first, zero)[0][2:]
    actual = fields(mesh, port, first, gain[:3])[0][3]
    for patch, m in zip(apparatus()[1], meters, strict=True):
        ids = patch.corners
        np.testing.assert_allclose(m.early, early[ids], atol=1e-10, rtol=0)
        np.testing.assert_allclose(m.late_zero, late[ids], atol=1e-10, rtol=0)
        if np.sum(m.weights*(actual[ids]-early[ids])) < m.gap-1e-10:
            raise ValueError('actual gains violate the margin')


def check_scores(means, pred, held):
    predicted = pred[:, MARKS-1]
    scale = math.sqrt(math.fsum(float(x)**2 for x in (predicted[1]-predicted[0]).flat)/3)
    for y in held:
        logits = (2*(predicted@y)-(predicted**2).sum(-1))/(6*max(1., scale))
        raw = np.exp(logits-logits.max())
        p = raw/math.fsum(raw.flat)
        q = probabilities(means[:, MARKS-1], y)
        np.testing.assert_allclose(p, q, atol=1e-6, rtol=0)
        for a, b in ((p, q), (p.sum(1), q.sum(1)), (p.sum(0), q.sum(0))):
            if a.argmax() != b.argmax():
                raise ValueError('unstable choice')


def signals(info, tape, rows):
    mesh, port, gain, total, raw, order, idx = contacts(info, tape)
    loads = (raw[:, CUT-1, 2]//3 % 3).astype(float)
    future = np.zeros((30-CUT, len(idx)))
    for row in future:
        for (u, v), edge in zip(order, idx, strict=True):
            z = (loads[u]+loads[v])/2
            row[edge] = z-loads[u]
            loads[u] = loads[v] = z
    drive = np.vstack((gain[:CUT], future))
    diff = tape['lo'][0]-tape['hi'][0]
    base = fields(mesh, port, diff, drive)
    sides = sorted({tuple(sorted((a, f[k-1]))) for f in info['faces'] for k, a in enumerate(f)})
    for start, trial in zip((0, 3), rows, strict=True):
        reached = {start}
        for _ in range(2):
            reached |= {i for side in sides if reached.intersection(side) for i in side}
        selected = np.array([set(side) <= reached for side in sides]) & (total % 2 == 0)
        if trial is None:
            if selected.any():
                raise ValueError('missed source')
            continue
        means, held, actual = trial
        if actual != np.sign(diff[selected][0]):
            raise ValueError('source polarity')
        opposite = diff.copy()
        opposite[selected] *= -1
        alt = fields(mesh, port, opposite, drive)
        for _ in range(7):
            reached |= {i for side in sides if reached.intersection(side) for i in side}
        target = sorted(set(range(162))-reached)
        edges = [i for i, (a, b) in enumerate(sides) if a in target and b in target]

        def panel(a, b):
            return np.column_stack((a[:, target].reshape(len(a), -1), b[:, edges]))

        pair = (base, alt) if actual == 1 else (alt, base)
        pred = np.stack([panel(a, b) for a, b in pair])
        measured = panel(tape['rate'][24:31:2], (tape['lo'][24:31:2]+tape['hi'][24:31:2])/2)
        np.testing.assert_array_equal(measured, held)
        np.testing.assert_allclose(pred, means, atol=1e-6, rtol=0)
        check_scores(means, pred, held)
