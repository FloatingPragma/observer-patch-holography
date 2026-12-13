"""Check all interval overlaps and both generators using explicit two-port evolution."""

import json

import numpy as np
from scipy.linalg import expm

from . import turns


def test_all_overlaps():
    got = turns.result()
    assert got == json.loads((turns.HERE / "turns.json").read_bytes())
    x, y = [turns.inverse(*v["registered"]) for v in got["probabilities"][:2]]

    # Compare the Cartesian product without the two-pointer algorithm.
    def edges(xs):
        return np.array([[float(v.a) - 1e-9, float(v.b) + 1e-9] for v in xs])

    a, b = edges(x), edges(y)
    shared = (a[:, 0, None] <= b[None, :, 1]) & (a[:, 1, None] >= b[None, :, 0])
    assert np.argwhere(shared).tolist() == [[0, 0]]
    assert all(t[-1, 1] > 1200 or 1200 - t[-1, 1] < 1.6 for t in (a, b))


def test_two_port_readout():
    table = turns.result()
    g, minus_one, w = map(float, table["alternative_g_r_minus_one_r_zero"])
    for row in table["probabilities"]:
        f = row["field"]
        for tag, h, d in (
            ("registered", np.pi / 4, (6 * f + 9) / 108),
            ("alternative", g, 2 * g * (w + f * (w - minus_one))),
        ):
            u = expm(-1j * np.array([[h, -h], [-h, h + d]]))
            p = abs(u[1, 0]) ** 2
            q = abs(u[1, 0] - u[1, 1]) ** 2 / 2
            np.testing.assert_allclose([p, q], row[tag], rtol=0, atol=3e-11)
