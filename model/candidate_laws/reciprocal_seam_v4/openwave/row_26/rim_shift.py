"""Vary the GH lottery on a frozen two-radius colour focus."""

from functools import cache
from itertools import product
import json
from pathlib import Path
import numpy as np
from . import spot_metric as m

OUT = Path(__file__).with_suffix(".json")
DIRECTIONS = np.array([[0, 0, 0], [1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])[
    [3, 2, 0, 4, 1]
] / np.sqrt(3)
POSITIONS = m.stations()[m.INDEX]
D2 = ((POSITIONS[:, None] - POSITIONS) ** 2).sum(2)
SCALE = 2**42


def program():
    inv = np.linalg.inv(np.column_stack([np.ones(5), POSITIONS, (POSITIONS**2).sum(1)]))
    rows = []
    for y in DIRECTIONS:
        a, b = [m.feature(m.CENTRE + r * y) @ inv for r in (0.02, 0.04)]
        amplitudes = np.linalg.solve(m.pilot(), np.r_[a, b[1:], 0.0])
        rows.append(
            np.rint(
                amplitudes.reshape(2, 5) * SCALE / np.linalg.norm(amplitudes)
            ).astype(int)
        )
    return np.array(rows)


def launches():
    q = program()
    a = q[:, 0, :] + 1j * q[:, 1, :]
    return a / np.linalg.norm(a, axis=1, keepdims=True)


@cache
def words():
    return np.array(
        [v for v in product(range(3), repeat=9) if v.count(0) >= 6], dtype=int
    )


def indices(w):
    key = 3 ** np.arange(9)
    order = words() @ key
    z = np.argsort(order)
    return z[np.searchsorted(order[z], w @ key)]


@cache
def perm(pair):
    i, j = map(m.NAMES.index, pair)
    w = words().copy()
    w[:, [i, j]] = w[:, [j, i]]
    return indices(w)


def step(a, lo, hi):
    for t in range(lo, hi):
        for e in m.LAYERS[t % 5]:
            a = ((1 - 1j) * a + (1 + 1j) * a[perm(e)]) / 2
    return a


def initial():
    a = np.zeros((len(words()), 5, 9), complex)
    for col, site in enumerate(m.INDEX):
        for tag in (1, 2):
            w = np.zeros((9, 9), int)
            w[:, site] = tag
            w[:, 6:8] = list(product(range(3), repeat=2))
            a[indices(w), :, np.arange(9)] += launches()[:, col] / np.sqrt(2)
    return a


def operator(p=None):
    rho = np.zeros((9, 9))
    if p is None:
        rho[0, 0] = 1
    else:
        flip = np.arange(9).reshape(3, 3).T.ravel()
        rho = ((1 + p) * np.eye(9) + (1 - 3 * p) * np.eye(9)[flip]) / 12
    return rho


def read(a, site=2):
    # Receiver's sum-minus-difference contrast, including misses with zero mean.
    w = words().copy()
    w = w[w[:, site] == 1]
    plus = a[indices(w)]
    w[:, site] = 2
    minus = a[indices(w)]
    return 2 * np.einsum("xji,xjk->jik", plus.conj(), minus).real


def counts(cut, stop):
    a = step(initial(), 1, cut)
    questions = [(), *((i,) for i in m.INDEX), (2, 3)]
    out = []
    for sites in questions:
        sign = (-1) ** (words()[:, list(sites)] == 1).sum(1)
        out.append(read(step(a * sign[:, None, None], cut, stop)))
    return np.array(out)


def tetra(vertices):
    q = np.delete(vertices, 2, axis=0)
    vol = abs(np.linalg.det(q[1:] - q[0])) / 6
    area = 0
    for i in range(4):
        a, b, c = np.delete(q, i, axis=0)
        area += np.linalg.norm(np.cross(b - a, c - a)) / 2
    return float(vol), float(area)


def result(raw, p):
    y = np.einsum("abij,ij->ab", raw, operator(p))
    idle = y[0]
    assert min(abs(idle)) > 1e-7
    weights = ((1 - y[1:6] / idle) / 2).T
    pts = weights @ POSITIONS
    q = weights @ D2 @ weights.T
    v, a = tetra(pts)
    return dict(
        odd=p,
        signs=y.T.tolist(),
        sum_defect=float(abs(weights.sum(1) - 1).max()),
        nonlinear=float(abs(y[-1] - y[3] - y[4] + idle).max()),
        self_squares=np.diag(q).tolist(),
        centre_shift=float(np.linalg.norm(pts[2] - m.CENTRE)),
        centroid_volume=v,
        centroid_area=a,
        shape=a / v ** (2 / 3),
    )


def report():
    out = []
    for cut, stop in ((1, 11), (6, 11), (1, 12)):
        raw = counts(cut, stop)
        cases = [result(raw, p) for p in (None, 1 / 6, 1 / 3, 1 / 2)]
        out.append(
            dict(
                phase_cut=cut,
                reception=stop,
                cases=cases,
                max_source_effect=float(
                    np.max(abs(np.array(cases[1]["signs"]) - cases[3]["signs"]))
                ),
            )
        )
    return dict(
        manifest_sha256=m.reg.DIGEST,
        scope="Neutral marker on the frozen two-radius survey. Trial signs and diagnostics only.",
        order=[3, 2, 0, 4, 1],
        scale=SCALE,
        launches=program().tolist(),
        cases=out,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
