"""Cross-port controls and confirmation of the robust matching certificate."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh

from . import joint_score as j
from .test_split_phase import EXTENDED


def receipt():
    return json.loads(Path(j.__file__).with_suffix(".json").read_bytes())


def test_no_uniform_mean():
    data = receipt()
    assert j.verify(data)
    for bank in ("forward", "adjoint"):
        p = np.asarray(data[bank]) / j.UNIT
        assert p.shape == (40, 16, 6) and p.min() > 0 and p.max() < 1


def test_coherent_control():
    h = j.constraints(receipt()) / j.SCALE
    m = np.einsum("i,ijk->jk", EXTENDED, h[:-1]) / np.abs(EXTENDED).sum()

    def band(a, b):
        out = eigvalsh(-m[a:b, a:b], -h[-1, a:b, a:b])
        return out[0], out[-1]

    assert band(6, 22)[1] < 0.00150 and band(22, 28)[1] < 0.00150
    np.testing.assert_allclose(
        band(6, 28), [-0.00317419, 0.00262830], atol=1e-8, rtol=0
    )
    assert 0.0022 < m[4, 4].real < 0.0023


def test_transpose_keeps_off_diagonal_order():
    data = j.e.m.sector(12)[0]
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in j.e.m.colour()]
    k = 4
    rng = np.random.default_rng(31)
    x, y = [
        rng.standard_normal((len(data[0]), 5, 1))
        + 1j * rng.standard_normal((len(data[0]), 5, 1))
        for _ in range(2)
    ]
    v, w = x.copy(), y.copy()
    j.e.m.gate(k, data, turns)(v)
    j.transposed(k, data, turns)(w)
    np.testing.assert_allclose((v * y).sum(), (x * w).sum(), atol=1e-10, rtol=0)
