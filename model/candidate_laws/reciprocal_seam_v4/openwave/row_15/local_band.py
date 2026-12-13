"""Recover a four-line preparation by a single holder's terminal trials."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..row_13 import steady_floor as f

s = f.s
IJ = np.triu_indices(4, 1)
STOPS = list(range(0, 241, 20))
LATER = 251


def probes():
    eye = np.eye(4)
    bank = list(eye)
    for a, b in zip(*IJ, strict=True):
        bank.extend((eye[a] + r * eye[b]) / np.sqrt(2) for r in (1, 1j))
    seed = np.array([1, -2 + 1j, 2j, 1 - 2j])
    bank.append(seed / np.linalg.norm(seed))
    return np.column_stack(bank)


def read(mounted=False):
    chart = s.wiring(mounted)
    raw = Path(f.__file__).with_suffix(".json").read_bytes()
    old = json.loads(raw)
    assert all(old[k] == v for k, v in chart.items())
    data = s.p.e.m.sector(10)[0]
    w, _, _, cuts = data
    centre = w[:, 4] == 4
    swaps = s.p.e.projection()[0]
    turns = [(np.eye(5) + a - 1j * (np.eye(5) - a)) / 2 for a in swaps]
    gates = [s.p.e.m.gate(k, data, turns) for k in range(9)]
    drift = np.exp(-1j * (cuts**2).sum(axis=1) / 108)
    x = (f.four()[0] @ probes()).reshape(-1, 5, 17)

    def rates(x, mask):
        return np.rint(s.UNIT * (abs(x[mask]) ** 2).sum((0, 1))).astype(int).tolist()

    def advance(x, n):
        x *= drift[:, None, None]
        for k in s.LAYERS[n % 4]:
            gates[k](x)

    pulses = []
    for factor in (-1j, 1j):
        y = x.copy()
        y[centre] *= factor
        for n in range(8):
            advance(y, n)
        pulses.append(rates(y, centre))
    lower = rates(x, w[:, 4] == 5)
    upper = []
    for n in range(LATER):
        if n in STOPS:
            upper.append(rates(x, centre))
        advance(x, n)
    return dict(
        **chart,
        floor_sha256=sha256(raw).hexdigest(),
        unit=s.UNIT,
        counts=STOPS,
        final=LATER,
        upper=upper,
        lower=lower,
        pulses=pulses,
        last_lower=rates(x, w[:, 9] == 5),
    )


def effect(rates):
    a = np.asarray(rates[:16]) / s.UNIT
    m = np.diag(a[:4]).astype(complex)
    for k, (i, j) in enumerate(zip(*IJ, strict=True)):
        h = (a[i] + a[j]) / 2
        m[i, j] = a[4 + 2 * k] - h - 1j * (a[5 + 2 * k] - h)
        m[j, i] = m[i, j].conjugate()
    return m


def recover(table):
    rates = [*table["upper"], table["lower"], table["pulses"][0]]
    obs = np.array([effect(v) for v in rates])
    d = obs.diagonal(axis1=1, axis2=2).real
    off = obs[:, IJ[0], IJ[1]]
    a = np.column_stack((d[:, :3] - d[:, 3:4], 2 * off.real, 2 * off.imag))
    b = np.array([v[-1] for v in rates]) / s.UNIT - d[:, 3]
    x = np.linalg.solve(a, b)
    rho = np.diag(np.r_[x[:3], 1 - sum(x[:3])]).astype(complex)
    rho[IJ] = x[3:9] + 1j * x[9:]
    rho[IJ[1], IJ[0]] = rho[IJ].conjugate()
    return rho, a


verify = s.replay("upper", "lower", "pulses", "last_lower")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
