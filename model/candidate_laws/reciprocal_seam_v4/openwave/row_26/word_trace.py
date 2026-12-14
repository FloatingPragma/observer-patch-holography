"""First matching on Level 4. Compare angular response to independent stress records."""

from hashlib import sha256
import json
from math import log, pi
from pathlib import Path

import numpy as np

from . import contact_clock as c
from . import stress_balance as s
from . import word_angles as a

OUT = Path(__file__).with_suffix(".json")
pack = a.pack


def arms(high):
    # Uniform within one pair sign, with the other three colours independent.
    def pair(j, op):
        return np.kron(np.eye(3**j), np.kron(op, np.eye(3 ** (3 - j)))) / (
            27 * np.trace(op)
        )

    odd = [pair(j, a.P) for j in range(4)]
    return {
        "high": high,
        **{f"odd_{j + 1}": rho for j, rho in enumerate(odd)},
        "inactive": (odd[1] + odd[3]) / 2,
        "opposite": (2 * high + pair(2, np.eye(9) - a.P)) / 3,
    }


def recover(q, q1):
    # Momentum balance from 480's empty wall inward. No repeat data used.
    sign = np.array([-1, 1, -1, 1, -1])
    energy = (q + q1) / 2
    flux = sign * (q - q1) / 2
    k = np.r_[-2 * np.cumsum((energy * sign)[::-1])[::-1], 0]
    return np.array([energy, flux, (k[1:] + k[:-1]) / 2])


def records(rho, layers, ops):
    # Read first replies on both sides of the same A step, on fresh copies.
    after = layers[0] @ rho @ layers[0].conj().T
    t, repeat, q, _, _ = s.readouts(rho, layers, 0)
    t1, _, q1, _, _ = s.readouts(after, layers, 1)
    # The common rotation symmetry makes one basis sufficient for the joint record.
    bulk = c.split(c.words(rho.diagonal().real))
    jac = np.array([a.transfer(pair, ops) for pair in a.samples(rho)])
    return (
        np.stack([t, t1]),
        repeat[::2],
        bulk,
        jac,
        recover(q, q1),
    )


def read():
    ref, high, layers, _ = c.prepare()
    ops = a.effects()
    t0, r0, base, j0, stress0 = records(ref, layers, ops)
    assert abs(j0 - np.eye(2) / 4).max() < 1e-13
    cases = {}
    for name, rho in arms(high).items():
        table, repeat, bulk, jac, stress = records(rho, layers, ops)
        e, f, pressure = stress - stress0
        area = -4 * np.trace(jac - j0, axis1=-2, axis2=-1).mean(axis=1)
        slope = -np.sum((bulk - base) * np.log(base))
        action = -2 * pi * (repeat - r0).sum()
        assert abs(slope + a.KA * area.sum()) < 1e-12
        assert abs(action - pi / 8 * (e - pressure).sum()) < 1e-12
        assert abs(slope - log(2) / (2 * pi) * action) < 1e-12
        cases[name] = dict(
            first=pack(table),
            repeat=pack(repeat),
            area=pack(area),
            frame_change=pack(np.max(abs(jac - j0))),
            entropy=pack(slope),
            action=pack(action),
            E=pack(e),
            F=pack(f),
            S=pack(pressure),
        )
    return dict(
        chart=c.c.m.t.src.shared_relays.preparation(4),
        inputs={
            p.name: sha256(p.read_bytes()).hexdigest()
            for p in (c.OUT, c.WITNESS, a.OUT, s.OUT)
        },
        unit=c.c.UNIT,
        reference=dict(first=pack(t0), repeat=pack(r0)),
        cases=cases,
        metric_stress=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
