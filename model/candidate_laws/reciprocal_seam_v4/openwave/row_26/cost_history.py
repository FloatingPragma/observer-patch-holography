"""Two exchange readings on one copy recover a nested modular comparison."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from sympy import Matrix

from . import nested_stress as ns

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**10
TESTS = [(1, 2), (1, 4), (2, 1), (2, 3), (3, 2)]
PICK = [0, 1, 3, 5, 6, 7, 8, 9, 10, 11]


def step(y, k):
    ids = np.arange(len(y)).reshape((2 if len(y) == 32 else 3,) * 5)
    for i in (k, k + 2):
        swap = ids.swapaxes(i, i + 1).ravel()
        y = y + 1j * y[swap]
        y = y - 1j * y[:, swap]
    return y / 4


def record(x, i=3):
    ids = np.arange(len(x)).reshape((2 if len(x) == 32 else 3,) * 5)
    edges = [ids.swapaxes(j, j + 1).ravel() for j in range(4)]
    u = edges[i - 1]
    rows = []
    for sign in (-1, 1):
        z = x + sign * x[u]
        z = (z + sign * z[:, u]) / 4
        row = []
        for n in range(4):
            for v in edges[n % 2 :: 2]:
                row.append(np.trace(z - z[v]).real / 2)
            z = step(z, n % 2)
        rows.append(row)
    return np.array(rows).T


def selected(x):
    records = record(x)
    return np.r_[np.trace(x).real, records[1, 0], records[2:7].ravel()][PICK]


def basis(dim):
    _, (a, b) = ns.src.o.model(dim)
    y = np.eye(32) if dim == 2 else ns.src.o.mean_plane()
    yield y
    for _ in range(5):
        y = 4 * b @ a @ y
        yield y + y.conj().T
        yield (y - y.conj().T) / 1j


def exact():
    def integer(z):
        scaled = np.array(z) * 512
        assert np.array_equal(scaled, scaled.round())
        return Matrix(scaled.astype(int).tolist())

    bank = list(basis(2))

    def full(x):
        return np.r_[x.trace().real, record(x, 1).ravel(), record(x, 3).ravel()]

    m = integer([full(x) for x in bank])
    ranks = []
    for n in range(4):
        ix = [0] + [1 + i + 16 * j for j in range(2) for i in range(4 * (n + 1))]
        ranks.append(m[:, ix].rank())
    table = integer([selected(x) for x in bank])
    assert table.rank() == 10
    return ranks


def signed(x):
    # Difference of the two local port exposures with sin(theta) = 1/2.
    ray = np.repeat([1, 0, 0], 81)
    z = 1j * (ray[:, None] - ray) * x
    for k in (0, 1, 0):
        z = step(z, k)
    return np.diag(z).real[(np.arange(len(x)) // 9) % 3 == 0].sum()


def calibration(ref):
    bank = list(basis(3))
    cols = ns.src.whole_meter(ref)
    table = np.array([selected(x) for x in bank])
    labels = np.array([[np.vdot(x, cols).real, signed(x)] for x in bank])
    ratios = np.linalg.norm(table, axis=1, keepdims=True)
    result = np.linalg.lstsq(table / ratios, labels / ratios, rcond=None)[0]
    assert np.max(abs((table @ result - labels) / ratios)) < 1e-10
    return result


def read():
    states, _ = ns.src.inputs()
    r = states["reference"]
    y = ns.direction() / ns.DEN
    dec = calibration(r)

    def pack(x):
        return np.rint(SCALE * x).astype(int).tolist()

    def report(x):
        p = selected(x)
        return dict(rates=pack(p), predictions=pack((p - selected(r)) @ dec))

    return dict(
        source=sha256(ns.OUT.read_bytes()).hexdigest(),
        ranks=exact(),
        tests=[list(p) for p in TESTS],
        scale=SCALE,
        coefficients=pack(dec),
        gain=pack(abs(dec[1:]).sum(0)),
        trials={
            k: report(x)
            for k, x in {
                "reference": r,
                "weak": states["one_percent"],
                "second": 0.99 * r + 0.01 * states["second_harmonic"],
                "minus": r - y,
                "plus": r + y,
            }.items()
        },
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
