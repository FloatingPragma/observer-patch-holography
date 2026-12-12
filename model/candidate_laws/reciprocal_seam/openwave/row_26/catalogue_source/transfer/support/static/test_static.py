"""A full return over a moving common field with a nonzero magnetic blank."""

import json
from . import read as r


def test_receipt():
    assert r.run() == json.loads(r.OUT.read_bytes())


def test_wait_and_return():
    import numpy as np

    links, o, d, c, _ = r.chart()
    areas = [
        len(g)
        for f in (r.leak.halo.PARENT, r.leak.halo.HALO)
        for g in json.loads(f.read_bytes())["faces"]
    ]
    C = np.array(c, float)
    A = np.array(areas, float)
    x = -np.array(d, float).T @ np.array([int(i in r.MAIN) for i in o])
    # An independent circulating pulse and a flux dipole.
    x += C[:, 1] + 2 * C[:, 8]
    b = np.zeros_like(A)
    b[:2] = [2, -2]
    y = x.copy()
    for i, j in r.WORD:
        y[links.index(tuple(sorted((i, j))))] += 1 if i > j else -1
    z = b.copy()
    jump = y - x

    def price(e, p):
        return (e @ e + (A * p) @ p - e @ C @ p / 3) / 36

    for _ in range(16):
        assert abs(price(y, z) - price(x, b) - 1 / 6) < 1e-12
        assert np.max(abs(y - jump - x)) < 1e-12
        assert np.max(abs(b - z)) < 1e-12
        b -= C.T @ x / (3 * A)
        x += C @ b / 3
        z -= C.T @ y / (3 * A)
        y += C @ z / 3
