"""Calibrate angular area from independent pulse transfers on a periodic patch."""

import argparse
from itertools import product
import json
from math import asin, sqrt

import numpy as np
from scipy import sparse
from scipy.linalg import eigvalsh

from .....receipts import matches
from ...consensus_code.optics import collider
from .pulse import H, HERE

AXES = np.array([[1, 0], [0.5, sqrt(3) / 2]])
DIRECTIONS = np.array([[1.0, 0], [0, 1.0], [1.0, 1.0], [1.0, -1.0]])
DIRECTIONS[2:] /= sqrt(2)
SHIFTS = list(product((0, 1, -1), repeat=2))
SIDES = (4, 8, 12, 16)
ANGLES = (0.08, 0.04)


class Patch:
    """The regular c2 angular chart repeated three times on each axis."""

    def __init__(self, side, join):
        n = side**2
        parent = np.arange(n)
        if join == 2:
            parent[[side, 1]] = 0
        elif join is not None:
            parent[(side, 1)[join]] = 0
        _, names, masses = np.unique(parent, return_inverse=True, return_counts=True)
        self.count = len(masses)
        self.weights = np.tile(masses, 9)
        assert sum(self.weights) == 9 * n

        def label(i, j):
            a, x = divmod(i, side)
            b, y = divmod(j, side)
            return ((a % 3) * 3 + b % 3) * self.count + names[x * side + y]

        edges = []
        for i, j in product(range(3 * side), repeat=2):
            u = label(i, j)
            for x, y in [(1, 0), (0, 1), (1, -1)]:
                v = label(i + x, j + y)
                if u != v:
                    edges.append((u, v))
        self.C = sparse.csr_matrix(
            (
                np.tile([1.0, -1.0], len(edges)),
                (np.repeat(np.arange(len(edges)), 2), np.ravel(edges)),
            ),
            shape=(len(edges), len(self.weights)),
        )

    def area(self, rule):
        assert rule == "corners"
        return self.weights


def arrivals(side, join, stepper):
    chart = Patch(side, join)
    n = chart.count
    e = chart.C[:, :n].toarray()
    b = np.zeros((9 * n, n))
    stepper(chart).step(e, b)
    # Store only nonzero reports in sixths. The detector learns no face mass.
    assert np.max(abs(6 * b - np.rint(6 * b))) < 1e-12
    r, c = np.nonzero(b)
    return dict(
        ports=n,
        sixths=np.column_stack((r, c, np.rint(6 * b[r, c]))).astype(int).tolist(),
    )


def speeds(records, side, angle):
    n = records["ports"]
    blocks = np.zeros((9 * n, n))
    rows, cols, values = np.array(records["sixths"]).T
    blocks[rows, cols] = -H * values / 6
    transfers = blocks.reshape(9, n, n)
    sample = []
    for direction in DIRECTIONS:
        phases = np.exp(1j * angle * (SHIFTS @ AXES @ direction))
        step = np.einsum("i,ijk->jk", phases, transfers)
        # Match the reciprocal gains from measured opposite transfers.
        # The argument is retained under diagonal similarity.
        both = np.abs(step) > 0
        step[both] *= np.sqrt(abs(step.T[both]) / abs(step[both]))
        np.testing.assert_allclose(step, step.T.conj(), atol=1e-12)
        low = eigvalsh(step, subset_by_index=[0, 0])[0]
        assert low > 0
        sample.append((2 * asin(sqrt(low) / 2) * side / angle) ** 2)
    return np.array(sample)


def read(records, side):
    a, b = [speeds(records, side, angle) for angle in ANGLES]
    x, y, plus, minus = (4 * b - a) / 3
    shear = plus - (x + y) / 2
    assert abs((x + y) / 2 - shear - minus) < 5e-9
    return np.array([[x, shear], [shear, y]])


def panel(side, stepper):
    n = side**2
    rows = []
    for join in (None, 0, 1):
        records = arrivals(side, join, stepper)
        d = read(records, side)
        if join is None:
            reference = np.linalg.det(d)
            expected = np.eye(2) / 6
        else:
            expected = (np.eye(2) + 2 * np.outer(AXES[join], AXES[join]) / (n - 1)) / 6
        np.testing.assert_allclose(d, expected, atol=4e-9, rtol=0)
        loss = n * (1 - sqrt(reference / np.linalg.det(d)))
        target = 0 if join is None else n * (1 - sqrt((n - 1) / (n + 1)))
        assert abs(loss - target) < 1e-4
        rows.append(
            dict(
                join=join,
                signals=records,
                speed_squared=d.round(7).tolist(),
                loss=round(loss, 5),
            )
        )
    return dict(side=side, rows=rows)


def result():
    _, stepper, digests = collider()
    return dict(
        collider=digests,
        phase_steps=ANGLES,
        panels=[panel(side, stepper) for side in SIDES],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    data = json.loads(json.dumps(result()))
    if parser.parse_args().verify:
        assert matches(HERE / "angular.json", data)
        print("Verified all pulse transfers, both join directions and held bearings.")
    else:
        print(json.dumps(data, separators=(",", ":")))
