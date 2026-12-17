"""Verify the tagged response independently with exact dyadic exchange arithmetic."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np

from ..journey.test_readings import assert_same
from ..scatter import radii
from . import probe as p

OCC = np.array(
    [[int(i in pair) for i in range(10)] for pair in combinations(range(10), 2)]
)
ENDS = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (3, 6), (6, 7), (7, 8), (8, 9))


def move(v, k):
    a, b = ENDS[k]
    index = {tuple(row): i for i, row in enumerate(OCC)}
    perm = np.arange(10)
    perm[[a, b]] = [b, a]
    slide = [index[tuple(row)] for row in OCC[:, perm]]
    return ((1 - 1j) * v + (1 + 1j) * v[slide]) / 2


def release(v):
    for k in (6, 5, 7, 3, 4, 1, 0, 2, 8):
        v = move(v, k)
    return v


def split():
    # Omit 1/sqrt(2) on each source column. The HY launch has unit norm.
    out = []
    for name in ("centre", "plus", "minus"):
        initial = OCC[:, [0, 2, 4]] + OCC[:, [1, 3, 5]] * [-1, -1, 1]
        v = initial * OCC[:, 8, None]
        for k in (*radii.BALANCED[name], 0, 2, 4, 6):
            v = move(v, k)
        out.append(v)
    x = np.hstack(out)
    assert np.array_equal((x.conj() * x).sum(axis=0), np.full(9, 2))
    return move(x, 8), move(move(move(x, 8), 8), 8)


def coherence(v):
    h = (OCC[:, 8, None] * OCC[:, :8]).T @ v
    y = (OCC[:, 9, None] * OCC[:, :8]).T @ v
    return (h.conj() * y).sum(axis=0)


def affine(values):
    table = values.reshape(3, 3)
    live = (table[:, 0] + table[:, 1]) / 2
    blank = table[:, 2]
    x, y, z = live - blank
    return ((live[:2] + blank[:2]).sum() / 4, (x + y) / 2, (x - y) / 2, (x - z) / 2)


def test_dyadic_returns():
    a, b = split()
    a, b = release(a), release(b)
    h = OCC[:, 8]
    assert affine((coherence(a) - coherence(b)) / 2) == (-7 / 16, 1 / 8, 0, 0)
    assert affine(h @ (a * a.conj()) / 2) == (9 / 64, 1 / 32, 0, 0)
    missed = release((1 - h[:, None]) * a)
    assert affine(h @ (missed * missed.conj()) / 2) == (
        889 / 2048,
        3 / 256,
        -1 / 64,
        1 / 1024,
    )
    a, b = release(a), release(b)
    assert affine((coherence(a) - coherence(b)) / 2) == (
        (-7 - 66j) / 256,
        (-2 - 4j) / 256,
        6 / 256,
        -2 / 256,
    )
    assert affine(h @ (a * a.conj()) / 2) == (83 / 128, 3 / 256, -3 / 256, 0)


def test_readout():
    data = p.run()
    assert_same(data, json.loads(Path(__file__).with_name("probe.json").read_text()))
    for rec in data["trials"]:
        assert sum(rec["first_second_miss"]) == p.N
        assert all(sum(t) == p.N for t in rec["quadratures"].values())
    rise, fall = data["trials"][1:3]
    assert rise["phase_advance"] - fall["phase_advance"] > 0.01
    assert rise["first_second_miss"][1] < fall["first_second_miss"][1]
    assert all(abs(rec["residual"][3]) > 2.5 * p.EPS for rec in data["trials"][-2:])
