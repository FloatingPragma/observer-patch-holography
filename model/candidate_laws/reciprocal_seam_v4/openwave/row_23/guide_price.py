"""One signed contact predicts the half splitting and its gradient constraint."""

import json
from math import asin, sin, sqrt, tan
from pathlib import Path

import numpy as np

from ..row_30 import waves

OUT = Path(__file__).with_suffix(".json")
PITCHES = (0.2, 1.0, 2.4, 3.0)


def decode(p, u):
    """One sharp lower launch. Use separate copies for charge and exchange."""
    z = 1 - 2 * u
    c = 1 - z * z / (2 * p)
    a = p + (1 - c) / 2
    w = asin(sqrt(a))
    g = w * sqrt(p / a)
    return c, g, g * z / p


def calibrated(c, p):
    w = asin(sqrt(p + (1 - c) / 2))
    b = p * (w / tan(w) - 1)
    return b / (2 * b - w * sin(2 * w))


def design(c, p):
    k = np.array(PITCHES)
    x = 1 - np.cos(k)
    om = np.arccos(c - p * x)
    j = k * np.sin(k)
    return np.column_stack((-np.ones_like(k), om * np.sin(om) / (p * j), 1 / j, x / j))


def tests(c, p):
    a = design(c, p)
    b = calibrated(c, p)
    reduced = np.column_stack((a[:, :2], a[:, 2] - b * a[:, 3]))
    inv = np.linalg.inv(reduced[:3])
    hold = reduced[3] @ inv
    # A unit p-gradient with c held constant violates the third column.
    return dict(
        dp_dc=b,
        gains=abs(inv).sum(1).tolist(),
        predict=hold.tolist(),
        missed=float(a[3, 3] - hold @ a[:3, 3]),
    )


def measure(links, f):
    s, ix, ext = waves.short.alternating(links, f, waves.PATH)
    sharp = s.evolve(1, np.eye(10)[ix[4]])[ix]
    p = float(abs(sharp[5]) ** 2)
    u = float(abs(sharp[4] - sharp[5]) ** 2 / 2)
    c, g, d = decode(p, u)
    rates = waves.rates(s, ix, 0.0)
    zero = rates["returns"][0]
    measured = sqrt((5 * sum(zero) - 1) / 2)
    return dict(
        f=f,
        transfer=p,
        odd=u,
        c=c,
        g=g,
        detuning=d,
        chi=d / (6 * f + 9),
        zero=zero,
        c_read=measured,
        k_star=2 * asin(abs(d) / (2 * g)),
        slopes=tests(measured, p),
    ), ext


def report():
    data = json.loads(Path(waves.__file__).with_suffix(".json").read_bytes())
    star = json.loads(OUT.with_name("star_lines.json").read_bytes())
    links = waves.wiring(False)
    assert data["manifest_sha256"] == waves.step.PIN
    runs = []
    for f in (-1, 0, -2):
        r, ext = measure(links, f)
        if f in (-1, 0):
            assert data["charged"][f + 1]["external"] == ext
        runs.append(r)
    return dict(
        manifest_sha256=waves.step.PIN,
        holders=list(waves.PATH),
        runs=runs,
        neutral_g=asin(sqrt(data["neutral"]["transfer"])),
        star_chi=star["chi"],
        pitches=list(PITCHES),
        radial_gradient=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
