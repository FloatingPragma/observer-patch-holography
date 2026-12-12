"""Exact pressure, holding impulse and local work spread on the 37-face support."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
AXES = ((1, 0), (0, 1), (-1, 1))
METRIC2 = np.array([[2, 1], [1, 2]])


def radius2(x):
    return np.sum((x @ METRIC2) * x, axis=-1) // 2


def chart():
    points = np.mgrid[-6:7, -6:7].reshape(2, -1).T.copy()
    index = {tuple(z): i for i, z in enumerate(points)}
    edges = [
        (i, index[tuple(z + b)])
        for i, z in enumerate(points)
        for b in AXES
        if tuple(z + b) in index
    ]
    i, j = np.array(edges).T
    diff = (
        np.eye(len(points), dtype=np.int64)[j] - np.eye(len(points), dtype=np.int64)[i]
    )
    G = diff.T @ diff
    v = radius2(points) <= 9
    F = G[:, v]
    assert F.shape[1] == 37 and np.count_nonzero(np.any(F, axis=1)) == 61
    assert not F[radius2(points) > 16].any()
    assert np.all(G.diagonal()[radius2(points) <= 25] == 6)
    return points, i, j, diff, G, F


def all_streams():
    """Check the 37-by-37 polarized forms including all off-diagonal terms."""
    x, i, j, D, L, F = chart()
    H = F.T @ F

    def sq(a):
        return a[:, :, None] * a[:, None, :]

    # Units of 1/216 work. Compare the actual free-step local work
    # to one redistribution with neighbour weights 1/18.
    e = D @ F
    stream = L @ F
    change = abs(D.T) @ sq(e).reshape(len(i), -1)
    change = (
        change.reshape(len(x), 37, 37)
        - stream[:, :, None] * F[:, None, :]
        - F[:, :, None] * stream[:, None, :]
    )
    spread = -(L @ sq(F).reshape(len(x), -1)).reshape(change.shape)
    np.testing.assert_array_equal(change, spread)
    np.testing.assert_array_equal(change.sum(axis=0), 0)
    np.testing.assert_array_equal(
        radius2(x) @ change.reshape(len(x), -1), 6 * H.ravel()
    )
    # The midpoint tensor of momentum is in units of 1/72. Use a
    # contravariant first index and lower the second by the axial metric.
    mid = x[i] + x[j]
    direction = (x[j] - x[i]) @ METRIC2
    jumps = (sq(F[i]) - sq(F[j])).reshape(len(i), -1)
    tensor = (
        (mid[:, :, None] * direction[:, None, :]).reshape(-1, 4).T @ jumps
    ).reshape(2, 2, 37, 37)
    np.testing.assert_array_equal(direction.T @ jumps, 0)
    np.testing.assert_array_equal(
        tensor, 6 * np.eye(2, dtype=int)[:, :, None, None] * H
    )
    return dict(
        inputs=F.shape[1],
        faces=int(np.any(F, axis=1).sum()),
        independent_entries=37 * 38 // 2,
        units_12_work_gram_trace=int(H.trace()),
    )


def example(f):
    x, i, j, D, L, _ = chart()
    values = np.array([f.get(tuple(z), 0) for z in x])
    F = L @ values
    B = 3 * F
    E = D @ F
    assert B.sum() == 0
    # Integer units. The free update from z=0 gives stream F.
    baseline = 2 * B**2
    released = baseline - 2 * F * (L @ F) + abs(D.T) @ (E**2)
    push = -(F[i] + F[j]) * E
    mid = x[i] + x[j]
    vel = (x[j] - x[i]) @ METRIC2

    def impulse(current):
        return mid.T @ ((-(F[i] + F[j]) * current)[:, None] * vel)

    pressure = impulse(E)
    support = impulse(-E)
    np.testing.assert_array_equal(pressure, -support)
    np.testing.assert_array_equal(D.T @ push, released - baseline)
    miss = np.all(x == 0, axis=1).astype(int)
    residual = impulse(E) + impulse(-E + D @ miss)
    assert np.any(residual)
    work = Fraction(int(baseline.sum()), 216)
    spread = Fraction(int(radius2(x) @ (released - baseline)), 216)
    # Alternative grouping, using each site's own flux times
    # its centred electric gradient. Its total momentum is unchanged.
    site = -(F[i, None] * x[i] + F[j, None] * x[j]) * E[:, None]
    ratio = Fraction(int(np.sum(site * vel)), 36) / (2 * work)
    assert ratio == 1 - Fraction(int(E @ E), 6 * int(F @ F))
    assert spread == work / 3

    def matrix(v):
        return [[str(Fraction(int(z), 72)) for z in row] for row in v]

    return dict(
        work=str(work),
        spread=str(spread),
        pressure=matrix(pressure),
        support=matrix(support),
        miss_one_return=matrix(residual),
        site_trace_fraction=str(ratio),
        electric_after_step=str(Fraction(int(E @ E), 108)),
    )


def run():
    return dict(
        bounds=all_streams(),
        central=example({(0, 0): 1}),
        off_axis=example({(0, 0): 1, (1, 0): -1, (0, 2): 2}),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    path = HERE / "readings.json"
    data = run()
    if parser.parse_args().verify:
        assert data == json.loads(path.read_text())
    else:
        path.write_text(json.dumps(data, indent=2) + "\n")
