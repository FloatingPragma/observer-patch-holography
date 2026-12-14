"""A calibrated two-angle comparison for all eight longitudinal stress slots."""

from hashlib import sha256
import json
from math import pi
from pathlib import Path

import numpy as np

from . import contact_tensor as t
from . import word_angles as w

OUT = Path(__file__).with_suffix(".json")
SHORT = np.array([True, True, False, True, False, True, True, False])
PACK = w.pack


def frames():
    for x, (y, z) in w.frame():
        yield x, (y, z)
        yield x, (-1j * z, 1j * y)


def short(theta):
    """Finite opposite-send differences on one contact. Branches kept apart here."""
    g = np.eye(9) - (1 + 1j) * w.P
    out = np.zeros((2, 24, 2, 2, 9, 9), complex)
    for f, (x, axes) in enumerate(frames()):
        for k, axis in enumerate(axes):
            reader = (w.project(x + axis) - w.project(x - axis)) / 2
            back = g.conj().T @ np.kron(reader, w.E) @ g
            for j, tilt in enumerate(axes):
                for sign in (-1, 1):
                    tag = w.project(np.cos(theta) * x + sign * np.sin(theta) * tilt)
                    reset = np.einsum("ab,ibja->ij", tag, back.reshape(3, 3, 3, 3))
                    pulse = np.kron(w.E, w.E + np.expm1(-1j * pi / 6) * tag)
                    out[0, f, k, j] += sign * np.kron(reset, w.E)
                    # Pulse around the other tilt. Send sign + means pulse at −theta.
                    out[1, f, k, j] -= sign * pulse.conj().T @ back @ pulse
    return out / (2 * np.sin(2 * theta))


def operators():
    # Each short secant is affine in cos(2 theta). Recover the derivative at zero.
    reset, phase = 2 * short(pi / 6) - short(pi / 4)
    return (reset + 2 * phase) / 3, w.effects()


def slopes(rho, layers, ops):
    # All six distinct routes live. After A, 480 waits in its launch colour.
    a = layers[0]
    after = a @ rho @ a.conj().T
    region = t.c.m.t.src.o.region
    left = region(rho, 0, 2)
    middle = region(rho, 2, 2)
    last = region(after, 3, 2)
    flip = np.arange(9).reshape(3, 3).T.ravel()
    # For the middle two-hop path only the other turn on 01 hits the receiver.
    # The analogous 291 to 481 path needs only 23 on the receiver.
    g = np.eye(9) - (1 + 1j) * w.P
    before = []
    for gate in [np.kron(g, np.eye(27)), np.kron(np.eye(9), np.kron(g, w.E))]:
        before.append(region(gate @ rho @ gate.conj().T, 1, 2))
    inputs = [
        left,
        left,
        before[0][np.ix_(flip, flip)],
        middle,
        before[1],
        middle,
        last,
        region(rho, 3, 2),
    ]
    changes = []
    for local, pair in zip(SHORT, inputs, strict=True):
        inv = 6 if local else 4
        mats = w.transfer(pair, ops[0 if local else 1])
        changes.append(2 - inv * np.trace(mats, axis1=1, axis2=2).mean())
    return np.array(changes)


def read():
    ref, high, layers, _ = t.j.prepare()
    ops = operators()
    assert abs(slopes(ref, layers, ops)).max() < 1e-13
    prior = json.loads(t.OUT.read_bytes())
    weights = np.array([t.sb.tickets(x) for x in t.sb.SPEED]) / t.SCALE
    cases = {}
    for name, rho in {"odd_pair": high, **dict(t.c.prepare())}.items():
        change = slopes(rho, layers, ops)
        angular = weights @ change
        prediction = -w.KA * angular
        row = prior["trials"][name]
        assert (
            np.max(abs(prediction - np.array(row["entropy"]) / prior["scale"])) < 6e-11
        )
        cases[name] = dict(
            slots=PACK(change), angular=PACK(angular), entropy=PACK(prediction)
        )
    return dict(
        inputs={
            p.name: sha256(p.read_bytes()).hexdigest()
            for p in (w.OUT, t.OUT, t.j.WITNESS)
        },
        unit=t.c.UNIT,
        chart=prior["chart"],
        cases=cases,
        spatial_area=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
