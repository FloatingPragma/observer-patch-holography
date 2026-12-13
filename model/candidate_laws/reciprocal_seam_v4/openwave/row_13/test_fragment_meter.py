"""Integer joint-rate bounds and a direct comparison on the uncut signed ten."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from . import fragment_meter as f
from .reader import probes
from ...runner import check

DATA = json.loads(Path(f.__file__).with_suffix(".json").read_bytes())


def above(bank, floor):
    """Check twice the Hermitian form, preserving the scale of the input."""
    a = sp.diag(*[2 * (x - floor) for x in bank[:6]])
    for t, (i, j) in enumerate(combinations(range(6), 2)):
        s = bank[i] + bank[j]
        a[i, j] = 2 * bank[6 + 2 * t] - s + sp.I * (s - 2 * bank[7 + 2 * t])
        a[j, i] = sp.conjugate(a[i, j])
    for n in range(1, 7):
        assert a[:n, :n].det(method="domain-ge") > 0


def test_rates():
    check(f.read(), DATA)
    rates = DATA["rates"]
    assert DATA["unit"] == 10**13
    assert all(len(row) == 36 and all(0 <= r <= f.UNIT for r in row) for row in rates)
    above(rates[0], 37_300_000 * 10)
    residual = [
        2500 * (a - b - c + d) - 7 * p for p, a, b, c, d in zip(*rates, strict=True)
    ]
    above(residual, 250 * 300_000)
    # 1e-11 total error per input port, 16 times that on each matrix.
    assert 16 * 100 * (4 * 2500 + 7) < 250 * 300_000
    p, a, b, c, d = DATA["disconnected"]
    assert p == rates[0] and a == c and b == d
    assert DATA["least_sharp_contrast"] > 0.057


def test_one_native_sweep():
    # Read a complex coherent N/P input without compressing the bridge.
    data, _, _ = f.e.m.sector(12)
    words, stride, codes, cuts = data
    y, z, _, _, _ = f.frames()
    full = np.column_stack([np.repeat(f.WORDS, 120, 0), np.tile(f.WORDS, (120, 1))])
    slots = np.searchsorted(codes, full @ stride)
    np.testing.assert_array_equal(words[slots], full)
    np.testing.assert_array_equal(
        slots[y.argmax(axis=0)],
        np.flatnonzero(
            (words[:, 5] == 0) & (words[:, 6] == 0) & (np.sum(cuts**2, 1) == 12)
        ),
    )
    # Both halves remain neutral and at least one central vacancy remains
    # on every output of the independent fragment price acting on y.
    assert not np.any(z[(full[:, 5] != 0) & (full[:, 6] != 0)])
    swaps, d = f.e.projection()
    ops = [(np.eye(5) + 1j * s) / (1 + 1j) for s in swaps]
    gates = [f.e.m.gate(k, data, ops) for k in range(11)]
    phase = np.exp(-1j * np.sum(cuts.astype(float) ** 2, axis=1) / 108)
    raw = json.loads(Path(f.e.__file__).with_suffix(".json").read_bytes())
    row = next(t for t in raw["release"] if t["count"] == 20)
    j = 13
    m = f.e.decode(row["fragment_block"]) @ probes()[j]
    launch = np.zeros((len(words), 5, 2), complex)
    launch[slots] = (
        np.outer(d, [1, 1])[None, :, :] * np.column_stack([y @ m, z @ m])[:, None, :]
    )
    for blocked in (False, True):
        v = launch.copy()
        for links in f.LAYERS:
            v *= phase[:, None, None]
            for k in links:
                if not blocked or k != 5:
                    gates[k](v)
        obs = [np.sum(abs(launch[:, :, 0]) ** 2)]
        for a, b in ((1, 0), (0, 1)):
            for sign in (1j, -1j):
                obs.append(np.sum(abs(launch[:, :, a] + sign * v[:, :, b]) ** 2) / 4)
        table = DATA["disconnected" if blocked else "rates"]
        np.testing.assert_allclose(
            obs, np.array(table)[:, j] / f.UNIT, atol=6e-14, rtol=0
        )
