"""Local reconstruction from two independent windows of terminal data."""

from fractions import Fraction as F
from math import sqrt

import numpy as np

from . import aligned, ends
from . import meeting_source as source

# Columns in order AC, AE, CE, FG. Last pair BD is the receiver.
PREPARATIONS = ((0, 2), (0, 4), (2, 4), (5, 6))
SCALED = ((-1, -1, 0), (-1, 0, 1), (-1, 1, 0), (2, 0, 0))


def frame(active, names, bank, opposite):
    # Each end integrates its own three calibrated responses.
    parents = {name: k for k, name in enumerate(names)}
    matrix = []
    steps = []
    for s in names:
        for t, (p, q, _) in active[s].items():
            if t not in parents or p not in ends.EVEN:
                continue
            matrix.append(
                np.eye(len(names))[parents[t]] - np.eye(len(names))[parents[s]]
            )
            steps.append(bank[(ends.ODD.index(q) if opposite else ends.EVEN.index(p))])
    centre = 1 if opposite else 2
    pos = np.linalg.solve(
        np.vstack([matrix, np.eye(len(names))[centre]]), np.vstack([steps, np.zeros(3)])
    )
    u, v, w = bank
    axes = np.array([u + v - 2 * w, u - v, u + v + w]) * (-1 if opposite else 1)
    axes /= np.linalg.norm(axes, axis=1)[:, None]
    return pos @ axes.T


def geometry(archive):
    active = source.inspect(archive)
    a, b, *_ = ends.calibration()
    x = frame(active, source.FORK, a, False)
    y = frame(active, source.FORK, b, True)
    # The common B report and the outward axes fix the orientation.
    np.testing.assert_allclose(x[1] - x, y, atol=1e-11, rtol=0)
    probes = np.array([*PREPARATIONS, (1, 3)])

    def read(pos):
        view = pos[probes]
        assert np.max(abs(view[:, 0, [0, 2]] - view[:, 1, [0, 2]])) < 1e-12
        return np.column_stack(
            [view.mean(axis=1), abs(view[:, 0, 1] - view[:, 1, 1]) / 2]
        )

    first, second = read(x), read(y)
    delta = first - first[-1]
    np.testing.assert_allclose(
        second - second[-1], delta * [-1, -1, -1, 1], atol=1e-11, rtol=0
    )
    direct = x[probes]
    raw = np.minimum.reduce(
        [
            ((direct[:, None] - q[None]) ** 2).sum(axis=-1).mean(axis=-1)
            for q in (direct, direct[:, ::-1])
        ]
    )
    height = (delta[:, 2, None] - delta[None, :, 2]) ** 2
    projected = delta[:, [0, 1, 3]]
    scaled = projected[:-1] / [aligned.B / sqrt(3), aligned.B, aligned.B]
    np.testing.assert_allclose(scaled, SCALED, rtol=0, atol=1e-11)
    np.testing.assert_allclose(raw[:-1, -1], 1, atol=1e-11, rtol=0)
    np.testing.assert_allclose(
        raw - height,
        ((projected[:, None] - projected[None]) ** 2).sum(axis=2),
        atol=1e-11,
        rtol=0,
    )

    def gram(squares):
        return (squares[:-1, -1, None] + squares[-1, None, :-1] - squares[:-1, :-1]) / 2

    return {
        "order": ["AC", "AE", "CE", "FG", "BD"],
        "first": first.tolist(),
        "second": second.tolist(),
        "raw_squares": raw.tolist(),
        "raw_spectrum": np.linalg.eigvalsh(gram(raw)).tolist(),
        "spatial_spectrum": np.linalg.eigvalsh(gram(raw - height)).tolist(),
        "scaled_relative": list(map(list, SCALED)),
    }


def early(r3, r4, r5):
    # From the three correlations with the independently randomized P.
    g = 8 * r4 - 4 * r3
    e = (16 * r3 + g - 1) / 3
    a = 2 - 32 * r5
    return (3 * g - 1, 1 - 2 * a - e - g, e)


def late(j6, j7, j8):
    # From joint effects alone, without single-site or early readings.
    s = 2 - 256 * j6
    g = (5 * s - (2048 * j8 - 54)) / 106
    y = (s - 9 * g) / 2
    return (3 * g - 1, y, (3 - 3 * y - 512 * j7) / 10)


def predict(x, y, z):
    g = (x + 1) / 3
    return (
        (2 - 2 * y - 9 * g) / 256,
        (3 - 3 * y - 10 * z) / 512,
        (54 + 10 * y - 61 * g) / 2048,
    )


def weights(x, y, z):
    g = (x + 1) / 3
    return ((1 - z - g - y) / 2, z, (1 - z - g + y) / 2, g)


def mix(rows, w, kind="uninterrupted"):
    assert sum(w) == 1 and min(w) >= 0

    def column(n, key):
        return sum(f * F(v) for f, v in zip(w, rows[n][kind][key], strict=True))

    signal = tuple(column(n, "from_sender") for n in (3, 4, 5))
    joint = tuple(column(n, "joint") for n in (6, 7, 8))
    decoded = early(*signal)
    assert decoded == late(*joint)
    assert weights(*decoded) == w and predict(*decoded) == joint
    assert (
        tuple(
            sum(f * v for f, v in zip(w, row, strict=True))
            for row in zip(*SCALED, strict=True)
        )
        == decoded
    )
    return {
        "weights": list(map(str, w)),
        "early": list(map(str, signal)),
        "joint": list(map(str, joint)),
        "scaled": list(map(str, decoded)),
    }


def propagation(decoder):
    zeros = (F(0),) * 3
    offset = decoder(*zeros)
    columns = [decoder(*(F(int(i == j)) for i in range(3))) for j in range(3)]
    return [str(sum(abs(c[i] - a) for c in columns)) for i, a in enumerate(offset)]


def reconstruct(archive, record):
    rows = record["by_count"]
    for r in rows:
        assert set(r["each_visit"]["joint"]) == {"0"}
    cases = [*np.eye(4, dtype=int).tolist(), [1, 0, 1, 0], [1, 2, 5, 3]]
    return {
        "geometry": geometry(archive),
        "tests": [mix(rows, tuple(F(k, sum(w)) for k in w)) for w in cases],
        "sensitivity": {"early": propagation(early), "joint": propagation(late)},
    }
