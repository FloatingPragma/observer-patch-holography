"""Test for a common direction invisible to the whole active sign comparison."""

import argparse
from itertools import product
import json
from math import comb
from pathlib import Path

import numpy as np

from . import records, hands, larger, active

CUT = np.log(30 / 0.01)


def posterior(v, port, bra, bits):
    """Integrate the first two moments by the degree-two Fourier coefficients."""
    grid = np.array(list(product(np.arange(5) * 2 * np.pi / 5, repeat=3)))
    k = np.array(list(product(np.arange(-2, 3), repeat=3)))
    mass = np.exp(-(k * k).sum(1) / 2)
    weights = np.column_stack(
        [
            mass,
            1j * mass[:, None] * k,
            ((np.eye(3) - k[:, :, None] * k[:, None, :]) * mass[:, None, None]).reshape(
                -1, 9
            ),
        ]
    )
    quadrature = np.exp(-1j * grid @ k.T) @ weights / 125
    np.testing.assert_allclose(quadrature.imag, 0, atol=1e-13)
    p = hands.probability(v, port, grid[:, None, :], bra)
    moments = np.where(bits[None, :], p, 1 - p).T @ quadrature.real
    if not np.all(moments[:, 0] > 0):
        raise ValueError("impossible sign")
    m = moments / moments[:, :1]
    mean = m[:, 1:4]
    cov = m[:, 4:].reshape(-1, 3, 3) - mean[:, :, None] * mean[:, None, :]
    if np.linalg.eigvalsh(cov).min() <= 0:
        raise ValueError("singular moments")
    return mean, cov


def rows(root, key):
    info, tape, signs, _ = larger.read(root, "spindle", key)
    result = []

    def record(t, i, y, v, k, x, bra, z):
        mean, cov = posterior(v, k, bra, z > 0)
        np.testing.assert_array_equal(
            np.sort(k, axis=1), np.tile([0, 1, 5], (len(k), 1))
        )
        result.append((x, mean, cov, k))

    measured = active.inspect(info, tape, signs, calibration=record)
    ref = json.loads((records.HERE / "larger.json").read_bytes())["cases"]["spindle"][
        key
    ]
    for col, value in measured["calibration"].items():
        np.testing.assert_allclose(value, ref["calibration"][col], atol=1e-6)
    return result[0]


def poly(x, mean, cov):
    """Coefficients of the log ratios lifted to degree six on the unit sphere."""

    def tensor(b):
        return b[:, :, None, None] * np.eye(3)

    def flatten(z):
        return z.reshape(len(x), 27)

    def matrix(y):
        w = flatten(y)
        return w.T @ (flatten(tensor(x)) - 0.5 * w)

    A = cov - np.eye(3)
    b = mean + np.einsum("nij,nj->ni", A, x)
    return {
        "linear": matrix(tensor(mean)),
        "quadratic": matrix(tensor(b) - A[:, :, :, None] * x[:, None, None, :]),
    }


def chart(M, index):
    """Fix the largest absolute component at +1. The other two range over [-1,1]."""
    powers = np.array(
        [np.bincount(u, minlength=3) for u in product(range(3), repeat=6)]
    )
    a, b = np.delete(powers, index, axis=1).T
    c = np.zeros((7, 7))
    np.add.at(c, (a, b), M.ravel())
    # Power x^j in the degree-6 Bernstein basis on [-1,1].
    B = np.array(
        [
            [
                sum(
                    comb(j, h) * 2**h * (-1) ** (j - h) * comb(i, h) / comb(6, h)
                    for h in range(min(i, j) + 1)
                )
                for j in range(7)
            ]
            for i in range(7)
        ]
    )
    return B @ c @ B.T


def split(c):
    """Simultaneous de Casteljau subdivision at both midpoints."""
    left = np.array([[comb(j, i) / 2**j for i in range(7)] for j in range(7)])
    halves = (left, left[::-1, ::-1])
    for a in halves:
        for b in halves:
            yield a @ c @ b.T


def bound(M, tol=0.002):
    """Bound the global infimum by Bernstein ratios on three closed charts."""
    cells = []
    upper = np.inf
    count = 0

    def add(top, base):
        nonlocal upper, count
        count += 1
        if np.min(base) <= 0:
            for a, b in zip(split(top), split(base), strict=True):
                add(a, b)
            return
        ratio = top / base
        upper = min(upper, float(np.min(ratio[::6, ::6])))
        cells.append((float(np.min(ratio)), top, base))

    for i in range(3):
        add(chart(M, i), chart(np.eye(27), i))
    while True:
        lo, top, base = cells.pop(min(range(len(cells)), key=lambda j: cells[j][0]))
        if lo >= upper - tol:
            return dict(lower=lo, upper=upper, cells=count)
        if count > 100000:
            raise ValueError("refine bound")
        for a, b in zip(split(top), split(base), strict=True):
            add(a, b)


def order(data, name):
    x, m, c, k = data
    if name == "slots":
        return x, m, c
    indices = np.argsort(k, axis=1)
    rows = np.arange(len(x))[:, None]
    return (
        x[rows, indices],
        m[rows, indices],
        c[rows[:, :, None], indices[:, :, None], indices[:, None, :]],
    )


def run(root):
    data = {k: rows(root, k) for k in larger.KEYS}
    data["pool"] = tuple(
        np.concatenate(col) for col in zip(*data.values(), strict=True)
    )
    out = {}
    for key, d in data.items():
        out[key] = {
            name: {tag: bound(M) for tag, M in poly(*order(d, name)).items()}
            for name in ("slots", "ports")
        }
        print(
            key,
            [
                (name, [round(z["lower"], 3) for z in q.values()])
                for name, q in out[key].items()
            ],
            flush=True,
        )
    return dict(threshold=CUT, cases=out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    data = run(p.parse_args().root)
    (records.HERE / "plane.json").write_text(
        json.dumps(data, indent=1, allow_nan=False) + "\n"
    )
