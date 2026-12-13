"""Whole-cut histories on both mobile two-line families, including disturbance."""

import json
from pathlib import Path

import numpy as np

from . import whole_move as a

DATA = json.loads(Path(a.__file__).with_suffix(".json").read_bytes())
ERR = 20_000  # per reconstructed effect, in billionths


def test_native():
    a.verify(a.read(), DATA)


def above(row, floor, err=ERR):
    # Exact minors on four probes after a scalar shift, all in billionths.
    i, j, x, y = map(int, row)
    h = floor + err
    assert i > h
    assert 4 * (i - h) * (j - h) > (2 * x - i - j) ** 2 + (2 * y - i - j) ** 2


def test_unconditional_and_relative_bounds():
    for name, module, key, whole, fixed, both, fraction, protected in [
        ("N", a.c.mobile, "by_upper", 10_400_000, 5_800_000, 4_600_000, 39, 22),
        ("P", a.c, "by_lower", 6_300_000, 3_500_000, 2_600_000, 36, 18),
    ]:
        old = json.loads(Path(module.__file__).with_suffix(".json").read_bytes())
        for item, ref in zip(DATA[name], old["paired"], strict=True):
            assert item["start"] == ref["start"]
            h = np.array(item["histories"])
            safe = h[1, 1]
            ends = np.array(item["fixed_ends"])
            total = h.sum((0, 1))
            assert max(abs(total - np.sum(ref[key], axis=0))) <= 3
            assert max(abs(safe - np.sum(item["whole_by_order"], axis=0))) <= 2
            above(safe, whole)
            above(ends, fixed)
            above(h[0, 0], both)
            for row in item["whole_by_order"]:
                above(row, 10_000)
            for row, percent in ((safe, fraction), (ends, protected)):
                above(100 * row - percent * total, 0, (100 + 4 * percent) * ERR)


def test_protected_subspace_and_incompatible_finer_sign():
    signs, det = a.s.p.e.projection()
    d = np.outer(det, det)
    e = np.eye(5)
    for k in (0, 2, 4):
        e = e @ (np.eye(5) + signs[k]) / 2
    assert np.linalg.norm(e @ d) < 1e-12
    assert np.linalg.norm(d @ signs[2] - signs[2] @ d) > 1
    for k in (0, 4):
        assert np.linalg.norm(signs[k] @ e - e) < 1e-12

    # Check each labelled incident layout without diagonalizing the sweep.
    for source, minority in ((a.s.Guide().data[0], 4), (a.c.layouts()[0], 5)):
        w = np.repeat(source, (source[0] == 4).sum(), axis=0)
        w[np.arange(len(w)), np.where(source == 4)[1]] = 0
        edge, layout, tail, _ = a.cuts.masks(w)
        near = layout & (w[:, 4:6] == 0).any(1)
        fixed = near & (w[:, [0, 1, 8, 9]] == 1).all(1)
        assert not tail[near].any() and (~edge[near]).any()
        assert fixed.sum() == 18 and edge[fixed].all()

        def order(words):
            return (words[words != 0].reshape(-1, 3, 3) == minority).any(2)

        for k in a.s.LAYERS[2]:
            u = w[fixed].copy()
            u[:, [k, k + 1]] = u[:, [k + 1, k]]
            assert np.array_equal(order(w[fixed]), order(u))
            assert (u[:, [0, 1, 8, 9]] == 1).all()
            assert (u[:, 4:6] == 0).any(1).all()
