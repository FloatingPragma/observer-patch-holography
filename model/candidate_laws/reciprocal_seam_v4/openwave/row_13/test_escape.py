"""A second propagation, terminal colour basis, calibrated bounds and controls."""

from itertools import combinations, permutations
from pathlib import Path
import json

import numpy as np
import pytest

from ...runner import check
from ...research.tie_code import study
from . import escape as e

SAVED = json.loads(Path(e.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(e.read(), SAVED)


def test_reach_and_floor():
    paths = {(0, 11)}
    for t in range(1, 13):
        for i in SAVED["layers"][(t - 1) % 4]:
            paths |= {
                tuple(sorted(i + 1 if j == i else i if j == i + 1 else j for j in v))
                for v in paths
            }
        assert ((5, 6) in paths) == (t >= 11)
    _, price, gap, floor = e.setup(*e.m.sector(12))
    assert gap.sum() == 1260
    assert (floor & ~gap).sum() == 0 and all(price[floor] == 12)
    # All floor words have the active pair vacant on every fourth count.
    assert SAVED["layers"][-1] == [5]


def test_measured_gram_and_erasures():
    for row in SAVED["release"]:
        if "trillionths" not in row:
            continue
        f = e.decode(row["fragment_block"])
        cutoff = row["certified_above_trillionths"]
        gram = e.certify(row["trillionths"], cutoff)
        np.testing.assert_allclose(gram, f.conj().T @ f, atol=1.5e-12, rtol=0)
        r = np.sqrt(cutoff / 10**12) * np.linalg.pinv(f)
        assert np.linalg.norm(r, 2) < 1
        np.testing.assert_allclose(
            r @ f, np.sqrt(cutoff / 10**12) * np.eye(6), atol=1e-14, rtol=0
        )
        with pytest.raises(ValueError):
            e.certify(row["trillionths"], 2 * cutoff)
        with pytest.raises(ValueError):
            e.certify([0] * 36, cutoff)
        with pytest.raises(ValueError):
            e.certify(row["trillionths"][:-1], cutoff)


def colours():
    # A basis built exclusively from pairs of determinant tensors.
    labels = sorted(set(permutations((1, 1, 2, 2, 3, 3))))

    def determinant(t):
        a, b, c = t
        return (b - a) * (c - a) * (c - b) // 2

    columns = []
    for pair in combinations(range(1, 6), 2):
        selected = (0, *pair)
        other = [j for j in range(6) if j not in selected]
        columns.append(
            [
                determinant([x[k] for k in selected])
                * determinant([x[k] for k in other])
                for x in labels
            ]
        )
    basis, s, _ = np.linalg.svd(np.array(columns, float).T, full_matrices=False)
    assert s[4] > 1 and s[5] < 1e-13
    q = basis[:, :5]
    launch = study.camera.camera.singlet(((0, 1), (2, 3), (4, 5)))
    start = q.T @ np.array([launch.get(x, 0) for x in labels]) / np.sqrt(48)
    end = q.T @ np.array(columns[0]) / 6
    assert abs(start @ start - 1) < 1e-13 and abs(end @ end - 1) < 1e-13
    end *= -np.sign(end @ start)
    swaps = []
    for j in range(5):
        ids = [labels.index(x[:j] + x[j : j + 2][::-1] + x[j + 2 :]) for x in labels]
        s = q.T @ q[ids]
        np.testing.assert_allclose(q @ s, q[ids], atol=1e-14, rtol=0)
        swaps.append(s)
    return swaps, start, end


def test_independent_colour_propagation():
    # One complex superposition using all source columns. Build swaps by sorting
    # words, evaluate each two-by-two exponential with scalar sin and cos.
    swaps, start, end = colours()
    data, _, _ = e.m.sector(12)
    w = data[0]
    increments = np.array([0, 1, 1, 1, 0, -3])[w]
    electric = np.cumsum(increments, axis=1)
    g = np.pi / 4
    rng = np.random.default_rng(1331)
    z = rng.normal(size=6) + 1j * rng.normal(size=6)
    z /= np.linalg.norm(z)
    active = np.flatnonzero((w[:, 0] == 0) & (w[:, -1] == 0))
    initial = np.zeros((len(w), 5), complex)
    for p in (0, 1):
        for x, weight in study.patterns(p).items():
            j = x.index(4 + p) // 3
            select = active[(w[active] == (0, *x, 4 + p, 0)).all(axis=1)]
            assert len(select) == 1
            initial[select] = (
                start * weight / (-1, 2, -1)[j] / np.sqrt(27) * z[3 * p + j]
            )
    assert abs(np.linalg.norm(initial) - 1) < 1e-13
    mask = (w[:, 5] == 0) & (w[:, 6] == 0) & ((electric**2).sum(1) == 12)
    v = initial.copy()
    rows = {row["count"]: row for row in SAVED["release"]}
    powers = 7 ** np.arange(11, -1, -1, dtype=np.int64)
    for count in range(1, 21):
        active = SAVED["layers"][(count - 1) % 4]
        idle = sorted(set(range(11)) - set(active))
        v *= np.exp(-1j * (electric[:, idle] ** 2).sum(axis=1) / 108)[:, None]
        for k in active:
            perm = w.copy()
            perm[:, [k, k + 1]] = w[:, [k + 1, k]]
            ix = np.argsort(perm @ powers)
            np.testing.assert_array_equal(perm, w[ix])
            flip = v[ix].copy()
            # Equal colours still exchange their hidden labels.
            both = (w[:, k] == 1) & (w[:, k + 1] == 1)
            ranks = (w[:, :k] == 1).sum(axis=1)
            for r, s in enumerate(swaps):
                pick = both & (ranks == r)
                flip[pick] = v[pick] @ s.T
            phase = electric[:, k] ** 2 / 108
            det = (phase - phase[ix]) / 2
            a = np.hypot(g, det)
            ratio = np.sin(a) / a
            v = np.exp(-1j * (phase - det + g))[:, None] * (
                (np.cos(a) - 1j * det * ratio)[:, None] * v
                + (1j * g * ratio)[:, None] * flip
            )
        if count % 4 == 0:
            row = rows[count]
            expected = e.decode(row["fragment_block"]) @ z
            np.testing.assert_allclose(v[mask] @ end, expected, atol=2e-13, rtol=0)
            assert (
                abs(np.vdot(initial, v) - np.vdot(z, e.decode(row["return_block"]) @ z))
                < 2e-13
            )
