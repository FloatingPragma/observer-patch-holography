"""Two signed colour transmissions from 290 to 291 on one continuing release."""

import json
from pathlib import Path

import numpy as np

from . import port_pulse, weak_contact as w

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12
SIGNS = (1, -1)
D = 1024
EPS = float(w.EPS)
GAIN = 2 * EPS / (1 + EPS**2)
Z = w.Z[0]
P = (1 + w.Z[1]) / 2


def mark(y, outcome):
    v = (1 + outcome * EPS * Z) / np.sqrt(2 * (1 + EPS**2))
    return v[:, None] * y * v


def send(x, sign, a):
    phase = np.exp(1j * sign * port_pulse.ANG * P)
    y = phase[:, None] * x * phase.conj()
    return a @ y @ a.conj().T


def plus(y):
    return ((1 + GAIN * Z) / 2) @ y.diagonal().real


def pair(x, a, b, wait=D):
    # First setting and answer, then the second setting. No conditioning.
    carry = np.linalg.matrix_power(b @ a, wait // 2 - 1) @ b
    first = []
    joint = []
    after = np.zeros_like(x)
    for s in SIGNS:
        y = send(x, s, a)
        first.append(plus(y))
        rows = []
        for result in SIGNS:
            branch = mark(y, result)
            after += branch / 2
            start = carry @ branch @ carry.conj().T
            rows.append([plus(send(start, t, a)) for t in SIGNS])
        joint.append(rows)
    second = np.sum(joint, axis=(0, 1)) / 2
    damage = np.linalg.norm(after - a @ x @ a.conj().T)
    assert damage < 0.00308
    return np.array(first), np.asarray(joint), second, damage


def read():
    meta, cases = w.pc.samples()
    assert meta["chart"] == w.c.shared_relays.preparation(4)
    _, (a, b) = w.pc.b.sr.inputs()
    readings = {}
    for name in ("A", "B"):
        x = cases[name]
        first, joint, second, damage = pair(x, a, b)
        delayed = pair(x, a, b, D + 2)[2]
        odd = (1 - np.trace(x[w.c.m.SWAPS[0]]).real) / 2
        expected = -(1 - 3 * odd) / 6
        assert abs((first[0] - first[1]) / GAIN - expected) < 1e-11
        assert abs(expected) > 0.0547
        out = joint.sum(axis=1)
        assert np.max(abs(first[0] + first[1] - 1 + GAIN / 3)) < 1e-11
        assert np.min(out[:, 1] - out[:, 0]) > 0.00012
        readings[name] = dict(
            odd=w.pack(odd),
            first_plus=w.pack(first),
            joint_plus=w.pack(joint),
            second_plus=w.pack(second),
            delayed_second_plus=w.pack(delayed),
            averaged_disturbance_frobenius=w.pack(damage),
        )
    return dict(
        **meta,
        unit=UNIT,
        signs=list(SIGNS),
        eps=str(w.EPS),
        separation=D,
        emitter=290,
        receiver=291,
        arrivals=[1, D + 1],
        delayed_arrivals=[1, D + 3],
        readings=readings,
        measured_proper_ratio=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
