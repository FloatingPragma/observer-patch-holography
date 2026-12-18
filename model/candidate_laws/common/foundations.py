"""The sixty registered pulse words on the stock, with the signs of their products."""

import json
from functools import cache

import numpy as np
from scipy.linalg import block_diag

from .cell import chart_operators, oriented_cell_frames, port_service
from .detector import TABLES, table


def close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-11, rtol=0)


def charts():
    """The 120 signed charts of the registered port maps on the five-level code, two per map."""
    frames = [np.array(frame.evalf(), dtype=float).T for frame in oriented_cell_frames()]
    frames = [frame / np.linalg.norm(frame, axis=1)[:, None] for frame in frames]
    rotations = json.loads((TABLES / "atomic-rechart.json").read_bytes())[
        "port_maps_and_native_word_witnesses"
    ]
    return [block_diag(*blocks) for blocks in chart_operators(frames, rotations)]


@cache
def lifts():
    """The sixty registered pulse words on the stock, with the signs of their products."""
    tab = table()
    maps = tab["permutation"][::2].astype(int)
    u = np.array([np.asarray(c, complex) for c in charts()])[::2]
    h = np.array(port_service())
    weak = np.diag([1, 1, 1, -1, -1])
    sign = np.zeros((60, 60), int)
    for a in range(60):
        close(u[a] @ h @ u[a].conj().T, h[maps[a]])
        for b in range(60):
            word, target = u[a] @ u[b], u[tab["product"][a, b]]
            sign[a, b] = not np.allclose(word, target, atol=1e-9)
            close(word, weak @ target if sign[a, b] else target)
    return tab["product"].astype(int), tab["inverse"].astype(int), sign
