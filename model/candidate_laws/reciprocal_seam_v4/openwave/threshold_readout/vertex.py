"""Separate a probe's charge response from the medium's motion on six holders."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...runner import check
from . import dressing as d

WAVES = {"broad": d.A + d.B, "fine": d.A - d.B}
SETTINGS = ("registered", "short", "pair")
ETA = 1 / 27
TILES = [(a, b) for a in range(3) for b in range(a + 2, 5)]
FLOOR = 0.00026


def order(law):
    words = [
        tuple(i for i, site in enumerate(d.SITES) if word[law.owners.index(site)] == 5)
        for word in law.words
    ]
    return [words.index(pair) for pair in d.PAIRS]


def change(profile, fields):
    """Two finite detector controls. Neither modifies the preceding release."""
    if profile == "registered":
        return np.zeros(len(fields))
    if profile == "short":
        return (fields @ WAVES["fine"]) ** 2 / (4 * 432)
    if profile == "pair":
        a, b = (abs(fields[:, [0, 4]]) > 4).astype(int).T
        return ETA * (a * b - 0.75 * (a + b))
    raise ValueError(profile)


def arms(chart, h, profile):
    # Pay the exterior on each arm. Undo only the supplied circulation
    # after one actual count without an intermediate position mark.
    result = []
    for u in (-h, h):
        s, f = d.sector(chart, u)
        ext = d.m.exterior_square(chart, chart["paths"], u)
        term = change(profile, f + u)
        g = s._generator(s.layers[0]) + np.diag(term)
        result.append(expm(-1j * g) * np.exp(-1j * ext / 108))
    return result


def record(gates, x, permutation):
    """Columns of x include their square-root mixture weights."""
    a, b = [u @ x for u in gates]

    def totals(z):
        return (abs(z) ** 2).sum(1)[permutation]

    w = (totals(a) + totals(b)) / 2
    return np.column_stack([w, totals(a + b) / 4, totals(a - 1j * b) / 4])


def decode(raw, h):
    w, p, q = np.asarray(raw).T
    z = 2 * p - w + 1j * (2 * q - w)
    if min(abs(z)) < FLOOR:
        raise ValueError("Missing conditional fringe")

    def ratio(a, b, c, e):
        i = d.PAIRS.index(tuple(sorted((a, b))))
        j = d.PAIRS.index(tuple(sorted((c, e))))
        return z[i] * z[j].conjugate()

    gradient = np.array(
        [
            [
                -np.angle(ratio(j + 1, s, j, s)) / 16
                for s in range(6)
                if s not in (j, j + 1)
            ]
            for j in range(5)
        ]
    )
    tiles = [
        -np.angle(ratio(a + 1, b, a, b) * ratio(a, b + 1, a + 1, b + 1))
        for a, b in TILES
    ]
    return dict(
        min_visibility=float(min(abs(z))),
        mean_by_cut=gradient.mean(1).tolist(),
        chi=float(h @ gradient.mean(1) / 4),
        tiles=list(map(float, tiles)),
        two_site_phase=float(-np.angle(ratio(1, 4, 0, 5))),
    )


def read(mounted=False):
    raw = Path(d.__file__).with_suffix(".json").read_bytes()
    old = json.loads(raw)
    chart = d.wiring(mounted)
    check(chart, old["chart"])
    cal = d.calibrate(chart)
    check(cal, old["calibration"])
    ground, f = d.sector(chart, np.zeros(5, int))
    permutation = order(ground)
    results = {}
    for name, h in WAVES.items():
        gates = arms(chart, h, "registered")
        data = {}
        gains = []
        for n in [2, 4]:
            response = []
            for sign in [-1, 1]:
                # Same earlier drive on both receiver arms. Remove it at
                # the stop before admitting the new two-arm probe.
                s, _ = d.sector(chart, sign * h)
                x = s.evolve(3 * n, np.ones(15) / np.sqrt(15))
                response.append(abs(x) ** 2 @ f)
                ports = record(gates, x[:, None], permutation)
                data[f"{n}_{sign}"] = dict(ports=ports.tolist(), **decode(ports, h))
            gain = float(1 + (response[1] - response[0]) @ h / 8)
            check(gain, old[name]["gain"][old["sweeps"].index(n)])
            gains.append(gain)
        for kind in SETTINGS:
            ports = record(arms(chart, h, kind), np.eye(15) / np.sqrt(15), permutation)
            data[kind] = dict(ports=ports.tolist(), **decode(ports, h))
        results[name] = dict(profile=h.tolist(), gains=gains, experiments=data)
    return dict(
        chart=chart,
        dressing_sha256=sha256(raw).hexdigest(),
        calibration=cal,
        positions=[list(x) for x in d.PAIRS],
        tiles=[list(x) for x in TILES],
        predicted_phase=32 * cal["chi"],
        sweeps=[2, 4],
        control_eta=ETA,
        results=results,
    )


if __name__ == "__main__":
    d.m.cli(read, __file__)
