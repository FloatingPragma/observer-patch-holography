"""Aperture cross-checks using only cut differences and measured occupied ranks."""

from pathlib import Path
import json
import numpy as np

from ...runner import check
from . import centre as c
from .test_fragment_shape import certify

SAVED = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(c.read(), SAVED)


def test_boundaries():
    (w, _, _, field), _, _ = c.f.e.m.sector(12)
    p, signed, group = c.detectors(w)
    assert (np.bincount(group) == 28).all()
    upper = np.nonzero(w == 4)[1].reshape(-1, 2)
    sites = np.where(w != 0)[1].reshape(-1, 10)
    leading = sites[:, 9] == upper[:, 1]
    field = np.pad(field, ((0, 0), (1, 0)))
    row = np.arange(len(w))[:, None]
    total = sites.sum(1)[:, None] - upper
    for r in range(1, 8):
        # Inclusive aperture [ceil(centre-r),floor(centre+r)].
        lo = np.maximum((total + 8) // 9 - r, 0)
        hi = np.minimum(total // 9 + r + 1, 12)
        charge = (field[row, hi] - field[row, lo]) / 3
        if r == 7:
            assert not charge.any()
            continue
        np.testing.assert_array_equal(p[f"fair{r}"], charge.mean(1))
        np.testing.assert_array_equal(p[f"low{r}"], charge.min(1))
        np.testing.assert_array_equal(p[f"leading{r}"], charge[:, 1] * leading)
        np.testing.assert_array_equal(
            signed[:, r - 1], (charge[:, 0] - charge[:, 1]) / 2
        )
    # A neutral leading nine can pass every pair-distance test and have a negative centre.
    i = np.flatnonzero((w == [4, 1, 1, 1, 1, 5, 1, 1, 0, 0, 5, 4]).all(axis=1)).item()
    assert p["leading1"][i] == -2 / 3 and total[i, 1] == 38
    x = sites[i, :9]
    q = np.array([0, 1, 1, 1, 1, -3, 1, 1, -3])
    assert [
        int((abs(x[None, :] - x[:, None]) <= r).sum(0) @ q) for r in range(1, 10)
    ] == [5, 8, 11, 12, 7, 8, 7, 5, 3]


def test_uniform_bounds():
    for t, data in SAVED["series"].items():
        banks = data["banks"]
        for i in range(1, 7):
            certify(banks[f"fair{i}"], 110_000_000)
            if i < 6:
                certify(banks[f"leading{i}"], 60_000_000)
                assert data["layout_lower"][i - 1][0] > 0.005
            if 2 <= i <= 5:
                certify(banks[f"bias{i}"], 180_000_000)
                assert data["layout_lower"][i - 1][0] > 0.013
            assert data["layout_lower"][i - 1][1] > 0.005
        assert banks["low1"][0] < -500_000_000
        # Reversing the effect is possible at the outermost aperture.
        assert data["limits"]["omit_right6"][0] < -0.002


def test_initial_mixture():
    # Independent of the gate matrices and of any positional trend after release.
    words = np.array(
        [c.f.e.m.word(layout, 0, j) for layout in c.f.e.m.LAYOUTS for j in range(3)]
    )
    assert words.shape == (81, 10)
    assert (words[:, 9] == 4).all()
    for label, n in ((1, 54), (5, 18), (4, 9)):
        assert ((words[:, :9] == label).sum(0) == n).all()
    assert not np.asarray([0, 1, 1, 1, 0, -3])[words].sum(0).any()
    np.testing.assert_allclose(SAVED["launch"]["leading_N"]["equal_mix"], 0, atol=1e-14)


def test_shells():
    import sympy as sp

    n = sp.eye(3).col_join(sp.zeros(3))
    p = sp.zeros(3).col_join(sp.eye(3))
    b = sp.Matrix([[1, 0], [-1, 1], [0, -1]])
    previous = json.loads(Path(c.f.__file__).with_suffix(".json").read_bytes())
    z = [0] * 36
    for t, d in SAVED["series"].items():
        u = d["banks"]["leading"]
        certify(u, 1_890_000_000, n)
        certify([-k for k in u], -2_190_000_000, n)
        # Rightmost occupied L means the leading nine carry net +1.
        positive = previous["series"][t]["banks"]["terminal_lower"]
        certify(positive, 3_090_000_000, p * b)
        certify([-k for k in positive], -2_810_000_000, n * b)
        for name in ("leading", "fair"):
            values = [z, *[d["banks"][f"{name}{i}"] for i in range(1, 7)], z]
            for i, (x, y) in enumerate(zip(values[:-1], values[1:], strict=True), 1):
                delta = [a - b for a, b in zip(y, x, strict=True)]
                if i == 7 and name == "leading":
                    assert not any(delta)
                    continue
                sign = 1 if i <= 3 else -1
                if i != 4 or name == "leading":
                    certify([sign * k for k in delta], 10_000_000, n)
                if i != 4 or (name == "leading" and t == "64"):
                    certify([sign * k for k in delta], 10_000_000, p)
                for label, sl in (("N", slice(0, 3)), ("P", slice(3, 6))):
                    lo, hi = d["shells"][name + "_" + label]["limits"][i - 1]
                    a = c.f.recover(delta)[sl, sl]
                    np.testing.assert_allclose(
                        np.linalg.eigvalsh(a)[[0, -1]], [lo, hi], atol=2e-9, rtol=0
                    )
                    if i == 4 and (name == "fair" or (label == "P" and t == "52")):
                        assert lo < 0 < hi
