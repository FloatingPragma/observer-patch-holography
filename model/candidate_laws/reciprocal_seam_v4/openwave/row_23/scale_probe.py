"""Charge-balanced spectral comparison on the held ten using two endpoint signs."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from ..threshold_readout import charged_ports as c

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12
STOPS = tuple(range(33))
# Companion lower, colour. End flux divided by 3 is +1, -1/3.
CHARGES = (1, -1 / 3)
LAYER = c.h.m.LAYERS


def records(g, x, *, blank=False, bias=0, quadratic=0, control=False):
    """First sign, hold, tagged last sign. Keep both first outcomes unnormalized."""
    w = g.data[0]
    q = g.data[-1][:, 8] / 3
    swap, ix = g.gates[8]
    assert np.linalg.norm(x.reshape(-1, 5)[w[:, 9] != 4]) < 1e-10
    y = np.column_stack(((x + swap @ x) / 2, (x - swap @ x) / 2))
    # On the reference keep the last two still, including their electric waits.
    layers = [
        g.layer(tuple(j for j in edges if not blank or j != 7)) for edges in LAYER
    ]
    pilot = q**2 * (w[:, 7] == 1) if control else 0
    turn = np.exp(-1j * np.repeat(bias * q + quadratic * q**2 + pilot, 5))[:, None]
    out = []
    for n in range(max(STOPS) + 1):
        if n in STOPS:
            assert abs(np.linalg.norm(y) ** 2 - 1) < 1e-10
            block = []
            for k in (5, 1):
                a = (w[:, 9] == 4) & (w[:, 8] == k)
                z = y.reshape(-1, 5, 2)
                left = z[a]
                right = z[ix[a]]
                block.append(
                    [
                        [
                            (abs(left + sign * phase * right) ** 2).sum((0, 1)) / 2
                            for sign in (1, -1)
                        ]
                        for phase in (1, -1j)
                    ]
                )
            out.append(block)
        if n != max(STOPS):
            for layer in layers:
                y = layer @ y
            y *= turn
    return np.array(out)


def phasors(panel):
    # n, tagged companion, quadrature, last sign, first sign
    signed = panel @ np.array([1, -1]) @ np.array([1, -1])
    return signed @ np.array([1, 1j])


def normalized(panel):
    z = phasors(panel)
    return z / z[0]


def balanced(z):
    return z[:, 0] * z[:, 1] ** 3


def read(mounted=False):
    chart, theta, _ = c.inputs(mounted)
    g = c.h.s.Guide()
    mask, sweep = c.sweep(g, 4)
    x = np.zeros(len(mask), complex)
    x[mask], _ = c.line(sweep, theta)
    # The sharp controls have U on 9 and either L or a colour on 8.
    w = g.data[0]
    probes = []
    for k in (5, 1):
        a = np.flatnonzero((w[:, 9] == 4) & (w[:, 8] == k) & (w[:, 7] == 4))[0]
        point = np.zeros_like(x)
        point[5 * a] = 1
        probes.append(point)
    trials = {}
    for key, kwargs in (
        ("base", {}),
        ("charge", dict(bias=0.2)),
        ("quadratic", dict(quadratic=0.15)),
        ("neighbour", dict(control=True)),
    ):
        live = records(g, x, **kwargs)
        parked = sum(records(g, t, blank=True, **kwargs) for t in probes)
        trials[key] = {
            tag: np.rint(value.reshape(len(STOPS), -1) * UNIT).astype(int).tolist()
            for tag, value in (("live", live), ("parked", parked))
        }
    return dict(
        **chart,
        nine_meter_sha256=sha256(
            Path(c.h.m.__file__).with_suffix(".json").read_bytes()
        ).hexdigest(),
        unit=UNIT,
        stops=list(STOPS),
        companions=["lower", "colour"],
        trials=trials,
    )


if __name__ == "__main__":
    import re

    data = json.dumps(read(), indent=2)
    compact = re.sub(r"\[[\s0-9,]+\]", lambda m: json.dumps(json.loads(m[0])), data)
    OUT.write_text(compact + "\n")
