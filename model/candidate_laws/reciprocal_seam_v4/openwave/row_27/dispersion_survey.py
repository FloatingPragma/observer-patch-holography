"""Cell phase calibration through the six material observers. No optical fit."""

from hashlib import sha256
from itertools import pairwise
import json
from math import acos, atan2, cos, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ...dynamics import Sector
from ..row_26 import six_radii as s

OUT = Path(__file__).with_suffix(".json")
H = 1 / 32768
T = 1 / 128
PITCH = (pi / 3, 2 * pi / 3, pi / 2)
RAYS = (np.array([1, 0]), np.array([1, 1]) / sqrt(2), np.array([1, 1j]) / sqrt(2))


def visits(chart):
    """All three turns are native. Return columns in guide order."""
    path = chart["holders"]
    order = np.argsort(chart["priorities"])
    edges = list(pairwise(path))
    sector = Sector(
        [edges[j] for j in order],
        {v: 1 + int(i == 0) for i, v in enumerate(path)},
        [chart["field"][j] for j in order],
    )
    assert [set(order[list(h)]) for h in sector.layers] == [{1, 3}, {0, 2, 4}]
    index = [path.index(sector.owners[w.index(2)]) for w in sector.words]
    return [
        np.column_stack([sector.evolve(n, v) for v in s.EYE])[
            np.ix_(np.argsort(index), np.argsort(index))
        ]
        for n in (1, 2, 3)
    ]


def launch(k, ray):
    return np.kron(np.exp(1j * (pi + k) * np.arange(-1, 2)), ray) / sqrt(3)


def ket(x):
    return np.outer(x, x.conj())


def report(u, source, state, detector, marked=False):
    # Work only in the changed block. The uniform reference gives 1/9.
    delta = ket(state) - s.EYE / 6
    v = u.conj().T @ detector

    def project(m):
        if marked:
            m = np.diag(np.diag(m))
        return float(np.vdot(v, m @ v).real)

    return [1 / 9 + project(T * source + sign * H * delta) for sign in (-1, 1)]


def readings(gates, source, k, marked=False):
    a, _, aba = gates

    def detector(ray):
        return np.r_[0, 0, ray, 0, 0]

    # The preimage is part of preparation. No intervention after release.
    prepared = [a.conj().T @ launch(k, ray) for ray in RAYS]
    return dict(
        fringe=[
            report(
                a, source, prepared[0], (s.EYE[0] - phase * s.EYE[2]) / sqrt(2), marked
            )
            for phase in (1, -1, 1j, -1j)
        ],
        back=[
            report(aba, source, state, detector(ray), marked)
            for state, ray in zip(prepared, RAYS, strict=True)
        ],
    )


def signal(pair):
    return (pair[1] - pair[0]) / (2 * H) + 1 / 6


def quadratures(row):
    a, b, c, d = map(signal, row["fringe"])
    return 1.5 * (a - b), 1.5 * (c - d)


def invert(row):
    x, y = quadratures(row)
    assert abs(x * x + y * y - 1) < 1e-9
    k = atan2(y, x)
    r = sum(signal(pair) for pair in row["back"])
    w = acos(sqrt((3 * r - 1) / 2))
    return k, w


def stencil(k, p):
    w = acos(1 - p * (1 - cos(k)))
    v = p * sin(k) / sin(w)
    d = k * (cos(k) / sin(k) - v * cos(w) / sin(w))
    return dict(k=k, omega=w, speed=v, elasticity=d)


def read():
    chart = json.loads(s.OUT.read_bytes())["chart"]
    gates = visits(chart)
    # Sharp emission from site 2 before the first active 12 turn.
    p = float(abs(gates[0][1, 2]) ** 2)
    launch_cases = dict(s.launches())
    arms = {name: v - launch_cases["dephased"] for name, v in launch_cases.items()}
    records = []
    for value in PITCH:
        rows = {}
        for k in (value, -value):
            samples = {name: readings(gates, m, k) for name, m in arms.items()}
            for sample in samples.values():
                wave, w = invert(sample)
                assert abs(wave - k) < 1e-9
                assert abs(w - stencil(abs(wave), p)["omega"]) < 1e-9
            rows["positive" if k > 0 else "negative"] = samples
        wave, _ = invert(rows["positive"]["dephased"])
        records.append(dict(calibration=stencil(wave, p), **rows))
    return dict(
        chart=chart,
        source_sha256=sha256(s.OUT.read_bytes()).hexdigest(),
        signed_strength=H,
        source_strength=T,
        transfer=p,
        records=records,
        marked=readings(gates, arms["inner"], PITCH[0], True),
        ray_flight_observed=False,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
