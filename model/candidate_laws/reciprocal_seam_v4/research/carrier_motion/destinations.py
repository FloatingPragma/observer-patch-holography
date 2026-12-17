"""Positions at one holder type under the two independent terminal ranges."""

import gzip
import hashlib
import json
from itertools import product
from math import sqrt

import numpy as np

from . import aligned, depth, ends
from .registration import HERE

FILE = HERE / "destinations.json.gz"
PIN = "94416f5cc68c319487adf94c62b5aef9ae00681a1d0d31408e30fa0f15ccc48b"
B = aligned.B
AXIAL = sqrt(3) * B
OFFSET = np.array([-2 * AXIAL / 3, 0, ends.HEIGHT, 0])
HORIZON = 32
CHECK_PAIR = (1597150754, 1597158445)


def read():
    source, data = aligned.read()
    raw = gzip.decompress(FILE.read_bytes())
    assert hashlib.sha256(raw).hexdigest() == PIN
    r = json.loads(raw)
    for key in ("release", "run", "manifest_sha256"):
        assert r[key] == source[key]
    assert (
        r["patch_receipt_sha256"]
        == hashlib.sha256((HERE / "slice.json").read_bytes()).hexdigest()
    )
    return source, data, r


def chart(board, origin, bank, reverse):
    # At the second origin use the directions outward from its own type.
    names, _, _, h, links = board
    u, v, w = bank
    basis = np.stack([u + v - 2 * w, u - v, u + v + w])
    basis /= np.linalg.norm(basis, axis=1)[:, None]
    np.testing.assert_allclose(basis @ basis.T, np.eye(3), rtol=0, atol=3e-12)
    steps = bank @ basis.T * (-1 if reverse else 1)
    root = int(np.searchsorted(names, origin))
    assert int(names[root]) == origin and h[root] == reverse
    position = np.full((len(names), 3), np.nan)
    position[root] = 0
    queue = [root]
    error = 0.0
    for i in queue:
        for step, j in zip(steps, links[i], strict=True):
            if j < 0:
                continue
            new = position[i] + (1 - 2 * int(h[i])) * step
            if np.isnan(position[j, 0]):
                position[j] = new
                queue.append(int(j))
            else:
                error = max(error, float(abs(position[j] - new).max()))
    assert error < 1e-10
    return position


def reflect(x):
    return x * [-1, -1, -1, 1] + OFFSET


def fifth_range(board, receipt):
    """Second team, with only the last directed increments at each stop.

    The sign at each booked arrival is positive. Use a standalone
    reference preparation, with neither the four ranges nor a pair chart.
    """
    names = board[0]
    site = chart(board, depth.SECOND, ends.calibration()[1], True)
    reports = receipt["reports"]
    electric = np.array([row[2] for row in reports[1:]])
    to = np.where(electric[:, :, 2] > 0, electric[:, :, 0], electric[:, :, 1])
    arrivals = np.vstack([reports[0][1], to])
    i = np.searchsorted(names, arrivals)
    refs = np.searchsorted(names, CHECK_PAIR)
    assert np.array_equal(names[i], arrivals) and np.array_equal(
        names[refs], CHECK_PAIR
    )
    return np.minimum.reduce(
        [
            ((site[i] - site[order]) ** 2).sum(axis=-1).mean(axis=-1)
            for order in (refs, refs[::-1])
        ]
    )


def decode(source, board, receipt):
    names = board[0]
    a, b, *_ = ends.calibration()
    x = chart(board, source["receiver_offset"], a, False)
    y = chart(board, depth.SECOND, b, True)
    rows = receipt["reports"]
    assert rows[0] == [-1, [1597152270, 1597158414], []]
    ids = np.array([row[1] for row in rows])
    index = np.searchsorted(names, ids)
    assert np.array_equal(names[index], ids) and np.all(index[:, 0] < index[:, 1])
    assert np.unique(ids, axis=0).shape == ids.shape
    observed = x[index]
    assert np.isfinite(observed).all()
    first = np.column_stack(
        [observed.mean(axis=1), abs(np.diff(observed[:, :, 1], axis=1)) / 2]
    )
    # Second observer has launch and signed increments. It receives no
    # subsequent site classifications in this calculation.
    fields = np.column_stack([y, y * y])
    electric = np.asarray([row[2] for row in rows[1:]])
    i, j = np.moveaxis(np.searchsorted(names, electric[:, :, :2]), -1, 0)
    assert np.array_equal(names[i], electric[:, :, 0]) and np.array_equal(
        names[j], electric[:, :, 1]
    )
    assert np.all(
        (i < j)
        & (abs(electric[:, :, 2]) == 1)
        & (electric[:, :, 2] == -electric[:, :, 3])
    )
    changes = -((fields[j] - fields[i]) * electric[:, :, 2:3]).sum(axis=1) / 2
    parent = np.array([row[0] for row in rows])
    counts = np.repeat(np.arange(HORIZON + 1), receipt["sizes"])
    assert len(counts) == len(rows)
    assert np.all(parent[1:] >= 0) and np.array_equal(
        counts[parent[1:]], counts[1:] - 1
    )
    moments = np.empty((len(rows), 6))
    moments[0] = fields[index[0]].mean(axis=0)
    for layer in range(1, HORIZON + 1):
        q = np.flatnonzero(counts == layer)
        moments[q] = moments[parent[q]] + changes[q - 1]
    variance = moments[:, 3:] - moments[:, :3] ** 2
    assert abs(variance[:, [0, 2]]).max() < 1e-10 and variance[:, 1].min() > 0
    second = np.column_stack([moments[:, :3], np.sqrt(variance[:, 1])])
    err = first - reflect(second)
    step_error = err[1:] - err[parent[1:]]
    errors = [
        float(np.linalg.norm(q, axis=1).max())
        for q in (err, step_error, (err[1:] - err[0]) / counts[1:, None])
    ]
    assert max(errors) < 1e-10
    return first, index, counts, errors, x


def run():
    source, data, r = read()
    board = aligned.patch(data)
    names, p, t, h, _ = board
    x, index, counts, errors, site = decode(source, board, r)
    i, j = index.T
    assert np.all(p[i] == p[j]) and np.all(h[i] == h[j])
    assert np.all(h[i] == counts % 2)
    assert max(abs(p[index]).max(), abs(t[index]).max()) < 2 * source["patch"]["radius"]
    y, z = t[i] + t[j], abs(t[i] - t[j])
    assert np.all(y % 2 == 0) and np.all(z % 2 == 0)
    xyz = np.column_stack([p[i], y // 2, z // 2]).astype(np.int64)
    prediction = np.column_stack(
        [AXIAL * (p[i] - 2 * h[i] / 3), B * y / 2, ends.HEIGHT * h[i], B * z / 2]
    )
    np.testing.assert_allclose(x, prediction, rtol=0, atol=1e-10)
    assert xyz[0].tolist() == [0, 0, 32]
    even = np.flatnonzero(h[i] == 0)
    targets = {tuple(xyz[k]): int(k) for k in even}
    assert len(targets) == len(even)
    # The exact squared ranges from launch are in units of B squared.
    square = (xyz - xyz[0]) ** 2 @ [3, 1, 1]
    limits = []
    for n in range(0, HORIZON + 1, 2):
        a = n // 2
        mask = even[counts[even] <= n]
        limits.append([n, 1 + 3 * a * (a + 1), len(mask), int(square[mask].max())])
    # The joint endpoints fill this rectangular grid. Its bounds were
    # selected by inspecting coverage, and are not a prediction.
    box = list(product(range(-1, 6), range(-5, 3), range(11, 18)))
    grid = np.array([targets[tuple(2 * k for k in q)] for q in box])
    cells = x[grid][:, [0, 1, 3]]
    np.testing.assert_allclose(
        cells, np.array(box) * [2 * AXIAL, 2 * B, 2 * B], rtol=0, atol=1e-10
    )
    stations = [
        grid[box.index(q)] for q in [(0, 0, 16), (1, 0, 16), (0, 1, 16), (0, 0, 17)]
    ]
    # Range to four reference pairs using both assignments of sightings.
    # Recover signed coordinates by differences of these squares.
    raw = site[index[even]]
    ref = site[index[stations]]
    rsq = np.minimum.reduce(
        [
            ((raw[:, None] - q[None]) ** 2).sum(axis=-1).mean(axis=-1)
            for q in (ref, ref[:, ::-1])
        ]
    )
    # Use only the four range columns from here through recovery. The
    # six inter-station ranges determine three perpendicular pitches.
    pitches2 = rsq[0, 1:]
    gram = (
        pitches2[:, None] + pitches2 - rsq[np.searchsorted(even, stations[1:]), 1:]
    ) / 2
    np.testing.assert_allclose(gram, np.diag(pitches2), rtol=0, atol=1e-10)
    recovered = (rsq[:, :1] - rsq[:, 1:] + pitches2) / (2 * np.sqrt(pitches2))
    error = float(abs(recovered - (x[even] - x[0])[:, [0, 1, 3]]).max())
    assert error < 1e-10
    mirror = [targets[(-2, -2, z)] for z in (34, 30)]
    assert counts[mirror].tolist() == [6, 6] and set(mirror).isdisjoint(stations)
    above, below = rsq[np.searchsorted(even, mirror)]
    np.testing.assert_allclose(above[:3], below[:3], rtol=0, atol=1e-10)
    assert abs(below[3] - above[3] - 16 * B**2) < 1e-10
    # Locate the fifth pair with its four calibration ranges. Do not
    # feed its comparison with any other stop into this prediction.
    fifth = targets[(4, 4, 26)]
    assert tuple(names[index[fifth]]) == CHECK_PAIR and fifth not in stations
    ref5 = recovered[np.searchsorted(even, fifth)]
    prediction = ((recovered - ref5) ** 2).sum(axis=1)
    measured = fifth_range(board, r)
    fifth_error = float(abs(prediction - measured[even]).max())
    assert fifth_error < 1e-9
    controls = []
    for key in [(0, -10, 42), (0, -14, 34)]:
        k = targets[key]
        controls.append(
            {
                "report": k,
                "sightings": names[index[k]].tolist(),
                "writes": int(counts[k]),
                "square_in_B_units": int(square[k]),
                "remaining_at_launch": len(set(index[0]) & set(index[k])),
            }
        )
    return {
        "manifest_sha256": source["manifest_sha256"],
        "uncompressed_sha256": PIN,
        "names": [source["receiver_offset"], depth.SECOND],
        "launch": names[index[0]].tolist(),
        "position_step_velocity_errors": errors,
        "even_counts": limits,
        "fifth": {
            "report": fifth,
            "sightings": list(CHECK_PAIR),
            "max_squared_error": fifth_error,
            "mirror_squares_over_B2": np.rint(measured[mirror] / B**2)
            .astype(int)
            .tolist(),
        },
        "grid": {
            "low": [-1, -5, 11],
            "high": [5, 2, 17],
            "reports": grid.tolist(),
            "stations": list(map(int, stations)),
            "mirror": mirror,
            "opposite_range_squares_over_B2": np.rint(np.stack([above, below]) / B**2)
            .astype(int)
            .tolist(),
            "reconstruction_error": error,
            "holder_count": len(np.unique(index[grid])),
        },
        "equal_distance": controls,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
