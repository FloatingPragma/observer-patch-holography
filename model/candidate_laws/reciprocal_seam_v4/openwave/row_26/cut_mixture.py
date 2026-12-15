"""Test the smeared scalar and its inverse on concealed mixtures of two releases."""

import json
from pathlib import Path

import numpy as np

from . import response_ranges as r, neutral_collision as n
from ..rest_reference.eligible import require

OUT = Path(__file__).with_suffix(".json")
LAM = (0, 0.25, 0.5, 0.75, 1)


def kernel(x, y, width=1):
    d = x - y
    return 1 / ((width + 1j * d[0]) ** 2 + d[1:] @ d[1:])


def mix(lam):
    return lam * r.ARMS["twinA"] + (1 - lam) * r.ARMS["twinB"]


def cut(x, direction):
    return x[0] - x[1:] @ direction


def gain(p, x):
    # Positive spectral combination of two opposite cuts.
    a, b = np.linalg.eigvalsh(p)
    axis = r.coordinates(p)[1:] / (b - a)
    return (a * cut(x, axis) + b * cut(x, -axis)) / 2


def rounded(z):
    return [round(float(z.real), 10), round(float(z.imag), 10)]


def controls(name, width):
    y = r.coordinates(r.Q.T @ r.ARMS[name] @ r.Q)
    tau = 1 - y[0]
    values = []
    swaps = []
    for lam in LAM:
        arm = mix(lam)
        x = r.coordinates(r.Q.T @ arm @ r.Q)
        t = n.collision(arm, arm)[0, 3]
        c = kernel(x, y, width)
        require(
            abs(1 / c - ((width + 1j * tau) ** 2 + 2 * t - 1)) < 1e-11,
            "two-copy inverse",
        )
        values.append(c)
        swaps.append(round(float(t), 10))
    require(abs(values[0] - values[-1]) < 1e-12, "matched arms")
    return dict(
        reference=name,
        width=width,
        lag=round(float(tau), 10),
        swap=swaps,
        field=[rounded(x) for x in values],
        midpoint_gap=round(float(abs(values[2] - values[0])), 10),
    )


def panel(key, f):
    _, arms = r.read(key, f)
    p = r.Q.T @ r.md.meter(key, f) @ r.Q
    values = {}
    for label, k in arms.items():
        expected = np.trace(p @ k).real
        require(abs(gain(p, r.coordinates(k)) - expected) < 1e-11, "opposite cuts")
        values[label] = round(float(expected), 10)
    require(abs(values["twinA"] - values["twinB"]) < 1e-9, "same gain")
    return values


def report():
    key, homes = r.v.find(r.md.GROUP)
    return dict(
        group=r.md.GROUP,
        homes=homes.tolist(),
        manifest_sha256=r.v.o.ci.g.PIN,
        orders_sha256=r.v.o.PIN,
        gain={str(f): panel(key, f) for f in r.v.FIELDS},
        twinA_weight=LAM,
        comparisons=[
            controls("centre", 1),
            controls("diluted", 1),
            controls("diluted", 0),
        ],
        observed_field=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
