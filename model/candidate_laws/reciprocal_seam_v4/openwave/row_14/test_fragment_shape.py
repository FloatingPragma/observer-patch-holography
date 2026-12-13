"""Signed profile on the exact breakup release and checks on the rounded probes."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from ...runner import check
from . import fragment_shape as f

SAVED = json.loads(Path(f.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(f.read(), SAVED)


def test_breakup_agreement():
    earlier = json.loads(Path(f.e.__file__).with_suffix(".json").read_bytes())
    for k in ("manifest", "holders", "layers", "priorities"):
        assert SAVED[k] == earlier[k]
    for row in earlier["release"]:
        t = row["count"]
        if str(t) not in SAVED["series"]:
            continue
        limits = SAVED["series"][str(t)]["limits"]
        for here, there in (("gap", "gap"), ("floor", "at_floor")):
            np.testing.assert_allclose(
                limits[here], row[there]["extremes"], rtol=0, atol=3e-13
            )


def test_every_terminal_word():
    # Derive the outward charge at each origin by differencing electric readings.
    data, _, _ = f.e.m.sector(12)
    w, _, _, cuts = data
    gap = (w[:, 5] == 0) & (w[:, 6] == 0)
    floor = gap & ((cuts**2).sum(axis=1) == 12)
    p = f.detectors(w, gap, floor)
    q = np.diff(cuts, axis=1, prepend=0)
    field = np.pad(cuts, ((0, 0), (1, 0)))
    ranks = q[q != 0].reshape(-1, 2, 4)
    last = w[w != 0].reshape(-1, 10)[:, -1]
    nine = (w != 0).copy()
    nine[np.arange(len(w)), np.where(w != 0)[1].reshape(-1, 10)[:, -1]] = False
    at = np.arange(12)
    for r in range(1, 11):
        total = field[:, np.minimum(at + r + 1, 12)] - field[:, np.maximum(at - r, 0)]
        eight = (total * (q != 0)).sum(axis=1)
        np.testing.assert_array_equal(eight / 24, p[f"C{r}"])
        np.testing.assert_array_equal(eight * gap / 24, p[f"gap_C{r}"])
        ninth = total[w == 4].reshape(-1, 2)
        pair = (eight[:, None] + ninth) / 27
        np.testing.assert_array_equal(pair.min(1), p[f"low_C{r}"])
        np.testing.assert_array_equal(pair.max(1), p[f"high_C{r}"])
        np.testing.assert_allclose(pair.mean(1), p[f"fair_C{r}"], atol=1e-14, rtol=0)
        np.testing.assert_array_equal(
            (total * nine).sum(axis=1) * (last == 4) / 27, p[f"neutral_C{r}"]
        )
    for r in (1, 2):
        keep = (ranks.sum(axis=2) == 0).all(axis=1)
        d = abs(at[:4, None] - at[:4])
        signed = (ranks @ (d <= r)).sum(axis=(1, 2))
        np.testing.assert_array_equal(signed * keep / 24, p["rank"])
        np.testing.assert_array_equal(np.full(16, -1 / 6), p["rank"][floor])
    for name, key in (
        ("moment", "C"),
        ("gap_moment", "gap_C"),
        ("neutral_nine", "neutral_C"),
    ):
        np.testing.assert_allclose(
            p[name], sum(p[key + str(i)] for i in range(1, 11)), atol=1e-14, rtol=0
        )


def certify(bank, floor, basis=None):
    """Check strictly above floor/UNIT for the supplied integer means."""
    a = sp.diag(*[2 * (x - floor) for x in bank[:6]])
    for k, (i, j) in enumerate(combinations(range(6), 2)):
        b = bank[i] + bank[j]
        a[i, j] = 2 * bank[6 + 2 * k] - b + sp.I * (b - 2 * bank[7 + 2 * k])
        a[j, i] = sp.conjugate(a[i, j])
    if basis is not None:
        a = basis.T * a * basis
    for n in range(1, a.rows + 1):
        assert a[:n, :n].det(method="domain-ge") > 0


def test_signed_tomography():
    rows = SAVED["series"]
    for t in (52, 64):
        bank = rows[str(t)]["banks"]
        for i in range(1, 11):
            certify(bank[f"C{i}"], 50_000_000)
            certify(bank[f"gap_C{i}"], 300_000)
            certify(bank[f"fair_C{i}"], 48_000_000)
            biased = [
                2 * x + y
                for x, y in zip(bank[f"low_C{i}"], bank[f"high_C{i}"], strict=True)
            ]
            certify(biased, 3 * 5_000_000)
            if i < 10:
                certify(bank[f"neutral_C{i}"], 11_000_000)
        certify(bank["fragment_rank"], 70_000)
        b = sp.Matrix([[1, 0], [-1, 1], [0, -1]])
        certify(
            bank["nine_low"],
            {52: 150_000_000, 64: 22_000_000}[t],
            b.col_join(sp.zeros(3, 2)),
        )
        certify(bank["nine_low"], 1_700_000_000, sp.zeros(3, 2).col_join(b))
        certify(bank["nine_high"], 5_200_000_000)
    assert rows["64"]["banks"]["nine_low"][2] < -140_000_000
    certify(rows["20"]["banks"]["gap_rank"], 1_500_000)
    certify(rows["20"]["banks"]["off_floor"], 700_000)
    for t in range(12, 65, 4):
        p = rows[str(t)]["limits"]
        assert p["rank"][0] > 0.0009
        for i in range(1, 11):
            if t >= 36:
                assert p[f"C{i}"][0] > 0.0004
            if t >= 40:
                assert p[f"gap_C{i}"][0] > 0.000018
                assert p[f"fair_C{i}"][0] > 0.0024
            if t >= 44:
                assert (2 * p[f"low_C{i}"][0] + p[f"high_C{i}"][0]) / 3 > 0.00023
            if t >= 32 and i < 10:
                assert p[f"neutral_C{i}"][0] > 0
