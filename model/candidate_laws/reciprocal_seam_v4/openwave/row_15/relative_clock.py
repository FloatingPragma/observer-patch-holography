"""Relative timing on the closed pair of ten-holder sweep lines."""

import numpy as np

from ..row_13 import steady_pair as p

HOLD = 6


def rates(a):
    a = np.asarray(a)
    assert np.all((a >= -1e-11) & (a <= 1 + 1e-11))
    return np.rint(p.UNIT * a).astype(int).tolist()


def ports(x, y):
    a, b = np.diag(x.conj().T @ y)
    z = a * b.conjugate()
    return [(1 + z.real) / 2, (1 - z.imag) / 2]


def read(mounted=False):
    g = p.Guide()
    data, v = p.source()
    assert np.max(data[3] ** 2) == 36
    assert np.max((data[3] ** 2).sum(1)) == 172
    x = v.copy()
    steps = []
    cuts = []
    odds = np.empty((9, 2))
    for layer in p.LAYERS:
        cuts.append(
            (data[3][:, :-1] ** 2).T @ (abs(x.reshape(-1, 5, 2)) ** 2).sum(1) / 36
        )
        for k in layer:
            odds[k] = np.sum(abs(x - g.gates[k][0] @ x) ** 2, axis=0) / 4
        y = g.layer(layer) @ x
        steps.append(ports(x, y))
        x = y
    cycle = ports(v, x)
    assert np.linalg.norm(x - v * np.diag(v.conj().T @ x)) < 1e-10
    odd = (g.eye - g.gates[2][0]) / 2
    initial = p.meter(v.conj().T @ (odd @ v))
    # Independent direct motion, without replacing sweeps by measured phases.
    live = (v @ p.probes()).reshape(-1, 5, 4)
    turns = [(np.eye(5) + a - 1j * (np.eye(5) - a)) / 2 for a in p.p.e.projection()[0]]
    drift = np.exp(-1j * (data[3] ** 2).sum(1) / 108)
    for _ in range(HOLD):
        for layer in p.LAYERS:
            live *= drift[:, None, None]
            for k in layer:
                p.p.e.m.gate(k, data, turns)(live)
    live = live.reshape(-1, 4)
    later = np.diag(live.conj().T @ (odd @ live)).real
    return dict(
        **p.wiring(mounted),
        unit=p.UNIT,
        indices=list(p.INDICES),
        hold=HOLD,
        steps=rates(steps),
        cycle=rates(cycle),
        cuts=rates(cuts),
        odds=rates(odds),
        initial=initial,
        later=rates(later),
    )


verify = p.replay("steps", "cycle", "cuts", "odds", "initial", "later")


if __name__ == "__main__":
    p.p.e.cli(read, __file__, verify=verify)
