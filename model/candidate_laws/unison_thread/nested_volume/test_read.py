"""Audit of the derivatives, actual packets and explicit radial rival."""

from fractions import Fraction as Q
import json
import shutil

import numpy as np
import pytest

from . import collect, read


def test_saved():
    record = read.report()
    assert record == json.loads((collect.HERE / "results.json").read_text())
    comparisons = 0
    for v in record["starts"].values():
        for anchor, rows in v["anchors"].items():
            comparisons += rows["support"][0]
            assert rows["support"][:2] == [v["writes"] - 22] * 2
            if anchor == "0":
                assert rows["support"][4:] == [22, 1, 1]
            for group in ("all", "low", "high"):
                assert rows["contact"]["shape"][group]["violations"] > 0
                assert rows["version"]["shape"][group]["violations"] == 0
            for order in ("contact", "version"):
                for h, _, d, n, empty, *_ in rows[order]["cells"]:
                    if h > 1 or order == "version":
                        assert empty == (n if h == d == 1 else 0)
    assert comparisons == 4062


def test_early_packets_and_direct_counts():
    for key, hist, shells, _, _ in collect.inputs():
        info, packet = collect.archive.inputs(key)
        for queued in (False, True):
            bounds = collect.sweep(info, packet["lab"], queued)
            n = bounds.shape[1]
            np.testing.assert_array_equal(
                collect.histogram(bounds), hist[:, :n, :n], strict=True
            )
        np.testing.assert_array_equal(shells, collect.shells(info))
        for h, shell in zip(hist, shells, strict=True):
            count = read.diamonds(h)
            dr = np.arange(len(shell))
            size = len(h)
            version = read.diamonds(read.versions(size, shell))
            for t in (22, size // 2, size - 16):
                for r in range(1, 17):
                    a, b = t - r - 1, t + r
                    assert count[a, b - 1] == h[a:b, a:b].sum()
                    assert version[a, b - 1] == shell @ np.maximum(0, 2 * (r - dr) + 1)
                for d in (0, 1):
                    for w in (1, 2, 4):
                        piece = h[t - 4 - w : t - 4, t + 4 + d - 1 : t + 4 + d + w - 1]
                        assert read.rectangle(count, t, 4, w, d) == piece.sum()


def test_hash(tmp_path):
    view = tmp_path / "subset"
    shutil.copytree(collect.VIEW, view)
    (view / "L3-1573001.npz").write_bytes(b"changed")
    with pytest.raises(ValueError, match="changed histogram"):
        list(collect.inputs(view))


def test_flat():
    # The cumulative flat diamond is pi/24 times the fourth power of the span.
    a = np.arange(70)
    v = np.maximum(0, a[None, :] - a[:, None]) ** 4
    for d in (0, 1):
        for h in (1, 2, 4):
            for r in (2, 4, 8):
                assert read.rectangle(v, 32, r, h, d) == 2 * read.flat_units(r, h, d)
    x = np.arange(1, 17)[None, :] ** 4
    out = read.shape(x, np.array([32]))
    assert out["violations"] == 0
    assert out["flat"][1] * 16 == out["flat"][2]


def test_rival():
    coeff = [5, -28, 27]
    assert sum(Q(c, 5 + 2 * k) for k, c in enumerate(coeff)) == 0
    assert sum(coeff) == 4
    assert sum(abs(c) * 2 ** (2 + 2 * k) for k, c in enumerate(coeff)) < 5000
    for eps in (Q(1, 5000), -Q(1, 5000)):
        f = 1 + eps * sum(coeff)
        area = f**2
        rate = 1 / f
        assert area != 1 and area * rate**2 == 1
