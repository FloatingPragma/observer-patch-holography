"""Certify a single repeating phase from four leaves, with no stationary input assumption."""

import json
from pathlib import Path

import numpy as np

from . import edge_action as a
from . import guide_balance as g
from . import seven_flow as f

OUT = Path(__file__).with_suffix(".json")
LEAVES = "AEFG"
PAIRS = ("AB", "ED", "FB", "GD")


def readings(rho, rounds=3):
    contacts = a.LAYERS
    start = [
        next(
            t for t in range(5, 9) if h in contacts[t % 4] or h[::-1] in contacts[t % 4]
        )
        for h in PAIRS
    ]
    keys = []
    for k in range(rounds):
        for h, t in zip(PAIRS, start, strict=True):
            u = t + 4 * k
            keys.extend(((u, h[0]), (u + 1, h[0]), (u, h[1]), (u, h)))
    return g.simulate(rho, keys).reshape(rounds, 4, 4)


def overlap(data):
    n, new, other, p = np.moveaxis(data, -1, 0)
    return ((n + new - p) + 1j * (other - new - p)) / 2


def residual(data, z):
    return data[..., 0] + data[..., 1] - 2 * (z.conjugate() * overlap(data)).real


def fake():
    v = np.array([3 + 11j, -11 - 23j, 13 + 23j, -13 - 11j, 11 + 3j, -7 + 9j, 9 - 7j])
    return np.outer(v, v.conj()) / np.vdot(v, v)


def report():
    o, v, _ = a.modes()
    table = []
    for j, w in enumerate(o):
        data = readings(np.outer(v[:, j], v[:, j].conj()))
        z = (overlap(data) / data[..., 0]).mean()
        np.testing.assert_allclose(z, np.exp(-1j * w), atol=1e-13)
        np.testing.assert_allclose(residual(data, z), 0, atol=1e-14)
        table.append(dict(z=f.pack(np.array([z.real, z.imag])), first=f.pack(data[0])))
    fake_data = readings(fake())
    return dict(
        manifest_sha256=a.DATA["manifest_sha256"],
        scale=f.SCALE,
        leaves=LEAVES,
        order=["leaf_pre", "leaf_post", "neighbour_pre", "odd_pre"],
        modes=table,
        false_pi=f.pack(fake_data),
        pi_residual=f.pack(residual(fake_data, -1)),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
