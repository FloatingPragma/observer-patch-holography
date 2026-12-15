"""Read the spin on the arriving lower, keeping all sixty chart slots coherent."""

import numpy as np

from ..charged_words.words import group
from ..chart_links import graph, source
from ..flux_turns import turns
from . import visit


def arrive(f, t=1, j=0):
    """Sort a measured half turn into the two senses of the same shift."""
    frame, _ = source.prepare()
    orbital = visit.launch(f)[:, -1]
    sigma = 1j*graph.generator(turns.axes()[j], left=True)
    split = [(np.eye(graph.N)+h*sigma)/2 for h in (1, -1)]
    parts = []
    for h, select in zip((1, -1), split, strict=True):
        wave = np.linalg.matrix_power(visit.advance(f, hand=h), t) @ orbital
        parts.append(np.outer(wave, select @ frame))
    return (parts[0]+parts[1]).reshape(visit.SIZE, 2, 2, graph.N)


def audit(f):
    v = arrive(f)
    turn = graph.generator(group().central, left=True)
    spin = 1j*graph.generator(turns.axes()[0], left=True)
    x = visit.prepare(f)[0]
    rows = []
    for receiver in (1, 2):
        a = v[receiver]
        y = x.conj() @ a[0]
        if np.linalg.norm(y) < 1e-6:
            raise ValueError("Unresolved outgoing spin")
        unit = y/np.linalg.norm(y)
        other = x.conj() @ a[1]
        other /= np.linalg.norm(other)
        rows.append(dict(receiver=receiver, arrival=float(np.linalg.norm(a)**2),
                         first_sign=float(np.linalg.norm(y)**2),
                         full_turn=float(np.vdot(unit, turn @ unit).real),
                         half_turn=float(np.vdot(unit, spin @ unit).real),
                         transverse=[[source.spin(y, j) for j in turns.axes()[1:]]
                                     for y in (unit, other)],
                         exchange=source.crossing(unit, unit),
                         ordinary=source.crossing(unit, unit, idle=True)))
    return dict(field=f, rows=rows)


def contact_check(f):
    """A different evaluation moves each half-turn component by explicit holder rolls."""
    x = source.prepare()[0]
    v = np.outer(visit.launch(f)[:, -1], x)
    tick, a, _, b = visit.steps(f)
    errors = []
    for index, j in enumerate(turns.axes()):
        sigma = 1j*graph.generator(j, left=True)
        w = v
        for t in range(1, 5):
            arm = (a @ tick @ w).reshape(visit.SIZE, 2, 2, graph.N)
            up = (arm+arm @ sigma.T)/2
            down = arm-up
            out = np.empty_like(arm)
            for k, s in enumerate((1, -1)):
                out[:, k] = np.roll(up[:, k], s, axis=0)+np.roll(down[:, k], -s, axis=0)
            w = b @ out.reshape(v.shape)
            expected = arrive(f, t, index)
            errors.append(np.linalg.norm(w-expected.reshape(v.shape)))
    return float(max(errors))
