"""Check two complete port readings, including in-flight alternatives."""

import json
from math import asin, sin, sqrt
from pathlib import Path

import numpy as np

from . import double_port as d

DATA = json.loads(Path(d.__file__).with_suffix(".json").read_bytes())


def test_ceiling():
    d.verify(d.read(), DATA)
    assert DATA["split_floor"] == 0.0022
    assert DATA["unit"] == 10**9 and DATA["phase"] == 1.82
    for key, cap, limit in (
        ("once", 1960, 0.0000069),
        ("filtered", 960, 0.00025),
        ("fourth", 801, 0.00034),
        ("high", 1600, 0.000047),
    ):
        d.w.p.verify(np.array(DATA[key]), True, cap)
        assert (
            sin(asin(sqrt(DATA["split_floor"])) - asin(sqrt(cap / 10**6))) ** 2 > limit
        )
    d.w.p.verify(np.array(DATA["unfiltered"]), False, 4800)
    d.w.p.verify(np.array(DATA["high"]), False, 1260)


def test_order_and_phase():
    # Compare compressed squared effects with the two native minus
    # operations, including the two origins inferred by reflection.
    w = d.w
    data, _ = w.p.layout()
    mask = w.divisions(data[0]).any(1)
    step = w.p.advance(data)
    rng = np.random.default_rng(415)
    keep = np.zeros_like(mask)
    keep[rng.choice(np.flatnonzero(mask), 96, replace=False)] = True
    ix = data[2].searchsorted(data[0][keep, ::-1] @ data[1])
    mirror = np.zeros_like(mask)
    mirror[ix] = True
    order = np.argsort(np.argsort(ix))
    v = w.columns(data, keep)
    z = rng.normal(size=(keep.sum(), 2)) + 1j * rng.normal(size=(keep.sum(), 2))
    z /= np.linalg.norm(z, axis=0)
    for j in range(4):
        a = d.contrast(data, keep, j)
        b = d.contrast(data, mirror, 3 - j)[:, order]
        q = (a.conj().T @ a).toarray()
        np.testing.assert_allclose(q, (b.conj().T @ b).toarray().T, atol=1e-13, rtol=0)
        x = (v @ z).copy()
        for _ in range(2):
            before = x.copy()
            for n in range(j, j + 4):
                step(x, n)
            x = (before - np.exp(1.82j) * x) / 2
        np.testing.assert_allclose(
            z.conj().T @ q @ z, x.conj().T @ x, atol=1e-13, rtol=0
        )
