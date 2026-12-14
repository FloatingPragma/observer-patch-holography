"""Measure ordinary repeats in four common bases on all native colour columns."""

from fractions import Fraction as F
import json

import numpy as np

from . import low_inner as m
from .test_contact_clock import DIGITS, native


def repeat(gate, columns, site):
    ids = np.moveaxis(np.arange(243).reshape((3,) * 5), site, 0).reshape(3, 81)
    k = np.arange(3)
    rays = np.vstack(
        [np.eye(3)]
        + [np.exp(2j * np.pi * (b * k**2 + np.outer(k, k)) / 3) / np.sqrt(3) for b in k]
    )
    # For each ray, project before the visit, then ask for that ray again.
    first = np.empty((243, 12, columns.shape[1]), complex)
    first[ids] = np.einsum("ra,rb,bpk->aprk", rays, rays.conj(), columns[ids])
    arrived = (gate @ first.reshape(243, -1)).reshape(first.shape)
    both = np.einsum("ra,aprk->prk", rays.conj(), arrived[ids])
    return np.sum(abs(both) ** 2) / 4


def test_ideal_margin():
    data = m.read()
    assert data == json.loads(m.OUT.read_bytes())
    eps = m.fb.base.RESIDUAL
    delta = eps / (F(1, 5) - eps)
    # For o and its approximation both above .61, |d(1/(3o))/do| < 1.
    assert F(1, 3) < F(61, 100) ** 2
    assert 2 * delta + F(1, 2 * m.UNIT) < F(data["ideal_error_units"], m.UNIT)
    low, changed = (t["repeats"] for t in data["trials"].values())
    assert low[0] == low[1] == low[2] == changed[0]
    assert low[1][0] == changed[1][0]
    assert low[1][1] - changed[1][1] - 6 > 130970000
    assert changed[2][0] - low[2][0] - 6 > 245770000


def test_native_stationary_and_marked_launch():
    data = json.loads(m.OUT.read_bytes())
    a, b = native()
    raw = m.fb.base.read()["witness"][data["line"]]
    ids = np.flatnonzero((DIGITS.max(axis=0) < 2) & (DIGITS.sum(axis=0) == 2))
    z = np.zeros(243, complex)
    z[ids] = np.array(raw["v"]) @ [1, 1j]
    z /= np.linalg.norm(z)
    # The common scalar phase drops out. The other branch is all colour 1.
    aligned = np.eye(243)[0]
    phase = np.vdot(aligned, b @ (a @ aligned))
    assert abs(abs(phase) - 1) < 1e-13
    target = complex(*raw["z"]) / data["multiplier_unit"]
    assert np.linalg.norm(b @ (a @ z) - phase * target * z) < 1e-11
    w = 1 / (3 * (3 - 4 * repeat(a, z[:, None], 1)))
    assert abs(w - data["weight"] / m.UNIT) < 5.1e-11
    for name, trial in data["trials"].items():
        vectors = [z] if name == "low" else [z * (DIGITS[4] == j) for j in (0, 1)]
        columns = np.column_stack(
            [np.sqrt(1 - w) * aligned] + [np.sqrt(w) * x for x in vectors]
        )
        for expected in trial["repeats"]:
            actual = [repeat(a, columns, j) for j in (1, 3)]
            np.testing.assert_allclose(
                actual, np.array(expected) / m.UNIT, rtol=0, atol=5.1e-11
            )
            # Later tests use fresh trials with no preceding repeat readout.
            columns = b @ (a @ columns)
