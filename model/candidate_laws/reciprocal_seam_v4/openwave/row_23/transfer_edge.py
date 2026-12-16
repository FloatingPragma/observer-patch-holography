"""When does a separated pair admit the same frequency at shifted pitch?"""

import json
from math import acos, asin, cos, hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

from ...dynamics import Sector
from ..rest_reference import branch_ratio as pair, sharp_return
from . import scale_action

OUT = Path(__file__).with_suffix(".json")


def guide(field):
    sites, base, i = pair.source(field)
    s = Sector(
        base.edges,
        dict.fromkeys(sites, 0) | {sites[0]: 5, sites[1]: 4},
        base.fluxes[i],
    )
    assert s.exterior == base.exterior
    u, v = [expm(-1j * s._generator(layer)) for layer in s.layers]
    cells = [tuple(sites.index(s.owners[w.index(j)]) for j in (5, 4)) for w in s.words]
    # The cross-half input rectangle contains the entire backward cone.
    return cells, v @ u


def single(turn, k):
    """Lower-frequency eigenvector in cell parity order. Fix even entry positive."""
    z = np.exp(1j * k)
    sweep = (turn * np.array([[1, z.conjugate()], [z, 1]])) @ turn
    vals, vec = np.linalg.eig(sweep)
    v = vec[:, np.argmin(-np.angle(vals))]
    return np.kron([1, z], v * np.exp(-1j * np.angle(v[0]))) / sqrt(2)


def profiles(field, line, k, upper_pitch):
    x, y = np.meshgrid(range(4), range(4, 8), indexing="ij")
    i = (x % 2) * (2 * pair.R) + pair.R + y - x - 1
    a = pair.lines(field, 0)[1][i, line] * (-1.0) ** (x // 2)
    lower, upper = pair.gates(field)
    b = np.outer(single(lower, k), single(upper, upper_pitch))
    return a / np.linalg.norm(a), b


def fringe(data, a, b):
    cells, sweep = data

    def lift(block, sign):
        ray = np.zeros((8, 8), complex)
        ray[:4, 4:] = block
        ray[4:, :4] = sign * block
        return np.array([ray[i] for i in cells]) / sqrt(2)

    # The reversed halves make the two launches orthogonal, independent of a,b.
    launch = (lift(a, 1)[:, None] + lift(b, -1)[:, None] * pair.Z) / sqrt(2)
    i, j = map(cells.index, [(2, 6), (0, 4)])
    rates = abs(np.stack([launch[i], launch[j], sweep[i] @ launch])) ** 2
    zero, side, after = rates @ pair.Z.conj() / 4
    return dict(
        rates=rates.tolist(),
        contrast=float(min(abs(zero), abs(side), abs(after))),
        pitch_change=float(np.angle(side / zero)),
        beat=float(-np.angle(after / zero)),
    )


def edges(a, p, q):
    t = sin(q / 2)
    lower = 2 * asin((a + 0.5 - hypot(p - 0.5, sqrt(2 * p) * t)) / 2)
    equal = pi - acos(a - p * t) - acos((1 - t) / 2)
    return lower, equal


def split(a, p, q, omega):
    """Predict, before the held read, one split with vanishing beat."""
    total = pi - q

    def gap(k):
        return pi - acos(a - p * cos(k)) - acos((1 - cos(total - k)) / 2) - omega

    return brentq(gap, total / 2, pi, xtol=1e-14)


def report():
    price = json.loads(scale_action.OUT.read_bytes())
    returns = json.loads(sharp_return.OUT.read_bytes())
    assert price["manifest"] == returns["manifest"] == pair.sg.PIN
    chi = price["controls"]["native"]["kernel"][0]
    panels, detunings = [], []
    for f in (-1, 0):
        data = guide(f)
        calibration = next(
            c
            for c in returns["tests"]
            if c["entry"] == 1235 and c["key"] == f"uniform_{f}"
        )
        x = sharp_return.invert(*calibration["rates"][1:4:2])
        p = x["transfer"]
        a = x["cosine"] - p
        w = acos(a - p) / 2
        detunings.append(2 * w * sqrt(1 - p / sin(w) ** 2))
        for j in (0, 1):

            def read(n, k=None):
                q = 6 * chi * n
                if k is None:
                    k = (pi - q) / 2
                return fringe(data, *profiles(f, j, k, pi - q - k))

            base = read(0)
            omega = edges(a, p, 0)[1] - base["beat"]
            windows = {
                n: [e - omega for e in edges(a, p, 6 * chi * n)] for n in (3, 4, 5)
            }
            n0 = min(n for n, (_, hi) in windows.items() if hi < 0)
            k = split(a, p, 6 * chi * n0, omega)
            compared = []
            for n in (3, 4, 5):
                compared.append(dict(n=n, window=windows[n], **read(n)))
            panels.append(
                dict(
                    field=f,
                    line=j,
                    transfer=p,
                    intercept=a,
                    base=base,
                    frequency=omega,
                    compared=compared,
                    shifted_split_4=read(4, pi / 2),
                    matched=dict(n=n0, lower_pitch=k, **read(n0, k)),
                )
            )
    return dict(
        manifest=price["manifest"],
        sites=price["holders"],
        chi=chi,
        detunings=detunings,
        panels=panels,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
