"""A phase gradient on the same five holders as the active double transfer."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ..row_26 import slab
from . import line_vertex as lv

OUT = Path(__file__).with_suffix(".json")
HOLDERS = [1941, 1949, 1951, 1950, 1938]
M = lv.m


def positions():
    arm, names, _, _, _, _, grid, err = slab.recover(4)
    survey = json.loads(slab.OUT.read_bytes())[3]
    assert arm["archive_sha256"] == survey["archive_sha256"]
    ids = np.searchsorted(names, HOLDERS)
    assert list(names[ids]) == HOLDERS and max(err) < 10**6
    a, b = slab.pilot()[1]
    x, z, y, t = (grid[ids] / (2 * slab.S)).T
    points = np.stack([a * x, b * y + a * t, b * z], axis=1)
    return np.round(points - points[2], 7)


def masks(xyz):
    # Design two probes and a check at the intermediate pitch.
    return [np.pi * f * xyz[:, 0] / abs(xyz[0, 0]) for f in (0.5, 1.5, 1)] + [
        np.pi * np.arange(-2, 3) / 2
    ]


def panel(f, masks, extra=0.0):
    """All ten words, without any intermediate read or selected result."""
    s = M.sector(f)
    join = M.pulse(s, 2)
    occupied = np.array(s.words)[:, [s.owners.index(h) for h in HOLDERS]] == 5
    phases = [np.exp(1j * (occupied @ phi))[:, None] for phi in masks]
    tag = np.where(occupied[:, 3:4], M.X, 1)
    first = tag * join[:, :1]
    bright = join[s.swaps[2, 0]]

    def terminal(v):
        return np.rint(M.SCALE * abs(bright @ (tag * v)) ** 2).astype(int).tolist()

    # Move the one transfer by whole swaps, pulse, and undo every booking.
    def ruler(edges, phase):
        v = first
        for j in edges:
            v = v[s.swaps[j]]
        v = phase * v
        for j in reversed(edges):
            v = v[s.swaps[j]]
        return terminal(v)

    calibration = [
        [terminal(first)] + [ruler(e, phase) for e in ([1, 0], [1], [], [3])]
        for phase in phases
    ]
    route = M.route(s, 1)
    arm = tag * (join @ route @ first)
    readout = route @ join

    def gate(edge):
        # Control only. Add a price at placement j=1 in the double sector.
        chosen = occupied[:, [1, 3, 4]].all(axis=1)
        h = s._generator([edge]) + np.diag(extra * chosen - s.electric[0])
        return expm(-1j * h)

    a, b = gate(1), gate(0)

    # End every comparison on B. The two calibrated output rows include
    # a common A on the input j=2 if the mask is applied after an odd count.
    def tail(v, odd):
        if odd:
            v = b @ v
        return terminal(readout @ (b @ (a @ v)))

    analyser = []
    for odd, prep in enumerate([arm, a @ arm]):
        bank = []
        for edges in ([0, 1, 0], [0], []):
            v = prep
            for edge in edges:
                v = v[s.swaps[edge]]
            bank.append(tail(v, odd))
        analyser.append(bank)
    v = arm
    training = []
    for n in range(7):
        training.append([tail(mask * v, n % 2) for mask in [1, *phases[:2]]])
        v = (a, b)[n % 2] @ v

    def held(phase):
        v = arm
        for n in range(14):
            if n == 5:
                v = phase * v
            v = (a, b)[n % 2] @ v
        return terminal(readout @ v)

    return dict(
        calibration=calibration,
        gain=terminal(readout @ arm),
        analyser=analyser,
        training=training,
        held=[held(p) for p in phases],
    )


def harmonic(probs, order=3):
    return np.asarray(probs) @ (M.X.conj() ** order) / (8 * M.SCALE)


def read(row, xyz):
    h = harmonic(row, 2)
    transfers = h[1:] / h[0]
    transfers /= abs(transfers)
    bonds = np.angle(
        np.r_[transfers[:2] / transfers[1:3], transfers[2], transfers[3] / transfers[2]]
    )
    d = np.diff(xyz, axis=0)
    k = np.linalg.solve(d[:3], bonds[:3])
    # exp(i(phi_3+phi_4-sum(left)+phi_j)), from single-transfer ratios.
    mask = np.prod(transfers[:3]) * transfers[3] / (transfers[2] * transfers[:3][::-1])
    return k, bonds, bonds[3] - d[3] @ k, mask


def invert(row, xyz, rho):
    readings = [read(c, xyz) for c in row["calibration"]]
    masks = [r[-1] for r in readings]
    basis = np.array([np.ones(3), *masks[:2]])
    analyser = harmonic(row["analyser"])
    data = harmonic(row["training"])
    v = np.linalg.solve(basis, data.T).T / analyser[np.arange(7) % 2]
    v /= rho ** (2 * (np.arange(7) // 2))[:, None]
    held = harmonic(row["held"]) / harmonic(row["gain"]) / rho**14
    return readings, v, held


def contrast(mask):
    c = (mask / mask[0]).real
    return (c - c.mean()) / (c[0] - c.mean())


def forecast(h, mask):
    a, b = [expm(-1j * v) for v in h]
    v = np.eye(3)[:, 2]
    for n in range(14):
        if n == 5:
            v = mask * v
        v = (a, b)[n % 2] @ v
    return v[2]


def report():
    xyz = positions()
    arms = [panel(f, masks(xyz)) for f in (-1, 0)]
    old = json.loads(lv.OUT.read_bytes())
    assert old["manifest_sha256"] == slab.MANIFESTS[3]
    return dict(
        release=old["release"],
        manifest_sha256=old["manifest_sha256"],
        vertex_sha256=sha256(lv.OUT.read_bytes()).hexdigest(),
        scale=M.SCALE,
        holders=HOLDERS,
        xyz=xyz.tolist(),
        fields=[-1, 0],
        arms=arms,
        control=panel(-1, masks(xyz)[:3], 1 / 24),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), separators=(",", ":")) + "\n")
