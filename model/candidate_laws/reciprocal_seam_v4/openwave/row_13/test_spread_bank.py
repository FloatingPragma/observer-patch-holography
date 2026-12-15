"""Integer path support and native two-colour checks for a shared supplier."""

import json
from itertools import combinations

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import Sector
from . import spread_bank as b

DATA = json.loads(b.OUT.read_bytes())


def statistics(w, weak):
    charges = [0 if x == 0 else 1 if x == 1 else weak for x in w]
    pair = [i for i, v in enumerate(w) if v == 1]
    cost = sum(sum(charges[i:]) ** 2 for i in range(1, len(w)))
    relative = -sum(
        charges[i] * charges[j] * (j - i) for i, j in combinations(range(len(w)), 2)
    )
    return cost, relative, pair[1] - pair[0]


@pytest.mark.parametrize("side", "NP")
def test_exact_support_and_ambiguity(side):
    weak = -3 if side == "N" else 0
    _, slots = b.r.g.m.d.launch.n.chart()
    assert slots[351:357].tolist() == [3, 1, 2, 1, 2, 3]
    hits = set()
    altered = set()
    for j in range(2, 5):
        start = [0, 0, 1, 1, 1, 0, 0]
        start[j] = 2
        price, relative, separation = statistics(start, weak)
        words = {tuple(start)}
        for step in range(1, 8):
            if slots[350] == step:
                assert all(w[0] == 0 for w in words)
            if slots[357] == step:
                assert all(w[-1] == 0 for w in words)
            for k in np.flatnonzero(slots[351:357] == step):
                words |= {w[:k] + (w[k + 1], w[k]) + w[k + 2 :] for w in words}
        for w in words:
            final, score, far = statistics(w, weak)
            level = b.CLICK[side] + final - price
            if level == 1:
                altered.add(w)
            if level not in b.LEVELS:
                continue
            assert far > separation and w[0] == 1
            hits.add((final - price, score - relative, w, level))
    target = (1, 0, 0, 1, 0, 0, 2)
    assert {(a, d) for a, d, _, _ in hits} == (
        {(24, 16), (32, 20)} if side == "N" else {(-6, -2), (-7, -1)}
    )
    assert len(hits) == (2 if side == "N" else 11)
    assert len([1 for _, _, w, _ in hits if w == target]) == 2
    if side == "N":
        # Adding level +1 allows the same click without that full span.
        assert (0, 1, 1, 0, 0, 2, 0) in altered
    else:
        assert {w for _, _, w, _ in hits} >= {(1, 0, 0, 1, 2, 0, 0), target}


@pytest.mark.parametrize("side", "NP")
def test_native_pricing_and_tomography(side):
    # The registered generator on two distinct positive colours. Include the
    # seven bank-conserving changes of price basis inside each total sector.
    homes, slots = b.r.g.m.d.launch.n.chart()
    path = homes[351:358]
    weak, e = (5, 1) if side == "N" else (4, -2)
    tr = Sector(
        list(zip(path[:-1], path[1:], strict=True)),
        dict(zip(path, [0, 0, 1, 2, weak, 0, 0], strict=True)),
        [e, e, e + 1, e + 2, 0, 0],
    )
    w = np.array(tr.words)[:, [tr.owners.index(i) for i in path]]
    start = np.zeros((len(w), 3))
    for j in range(3):
        start[:, j] = ((w[:, 2:5] != 0).all(1) & (w[:, j + 2] == weak)) / np.sqrt(2)
    p = np.diag(tr._generator([])).real * 108
    old = np.rint(np.diag(start.T @ (p[:, None] * start))).astype(int)
    np.testing.assert_array_equal(old, [7, 7, 15] if side == "N" else [13, 10, 9])
    np.testing.assert_allclose(p, np.rint(p), atol=1e-11)
    p = np.rint(p).astype(int)
    v = start.copy()
    for t in range(1, 8):
        h = tr._generator(np.flatnonzero(slots[351:357] == t))
        v = expm(-1j * h) @ v
    out = b.read(side, slots)
    hit = (w[:, 0] != 0) & (w[:, 3] != 0) & (w[:, 6] == weak)
    assert hit.sum() == 2
    np.testing.assert_allclose(out["bare_spread"], b.r.gram(v[hit]), atol=1e-12)
    for key in ("spread", "loss", "relative"):
        np.testing.assert_allclose(
            4 * out["pure_" + key] - 3 * out["mixed_" + key],
            out["bare_" + key],
            atol=1e-12,
        )
    np.testing.assert_allclose(out["pure_joint"] * 4, out["bare_spread"], atol=1e-12)
    # An independent total-sector sum. At fixed total the scheduled product
    # acts on v. Terminal cost p leaves just one corresponding bank value.
    debit = np.diag(np.mean(b.LEVELS) * np.ones(3)).astype(complex)
    click = np.zeros_like(debit)
    for total in sorted({q + level for q in old for level in b.LEVELS}):
        z = v * np.isin(total - old, b.LEVELS) / 2
        debit -= z.conj().T @ ((total - p)[:, None] * z)
        click += b.r.gram(z[total - p == b.CLICK[side]])
    np.testing.assert_allclose(out["pure_loss"], debit, atol=2e-12)
    np.testing.assert_allclose(out["pure_click"], click, atol=1e-12)
    eigen = np.linalg.eigvalsh(out["bare_loss"])
    assert eigen[0] < -2 and eigen[-1] > 0.34
    if side == "N":
        # Weighted row dominance of the unmetered internal change minus I.
        matrix = out["bare_relative"] - np.eye(3)
        weights = np.array([2, 3, 5])
        diagonal = matrix.diagonal().real
        assert np.min(2 * diagonal * weights - abs(matrix) @ weights) > 0.30
    else:
        assert np.linalg.eigvalsh(out["bare_relative"])[-1] > 0.13


def bounds(entries):
    a, b0, x, y = np.array(entries) / DATA["scale"]
    mean = (a + b0) / 2
    spread = np.linalg.norm([a - mean, x - mean, y - mean])
    return mean - spread, mean + spread


def test_receipt_and_margins():
    latest = b.report()
    assert latest["manifest"] == DATA["manifest"]
    assert latest["holders"] == DATA["holders"]
    assert list(latest["level_offsets"]) == DATA["level_offsets"]
    assert latest["click_offsets"] == DATA["click_offsets"]
    ds = [y - x for x, y in combinations(b.LEVELS, 2)]
    assert all(ds.count(i) == 1 for i in (1, 3, 4, 8))
    for side in "NP":
        target = DATA[side]["per_attempt"]
        for key, p in latest[side]["per_attempt"].items():
            np.testing.assert_allclose(p, target[key], atol=20, rtol=0)
        for key, p in latest[side]["arbitrary_weak_spectra"].items():
            np.testing.assert_allclose(
                p, DATA[side]["arbitrary_weak_spectra"][key], atol=1e-8, rtol=0
            )
        for typ in ("loss", "relative"):
            lo, hi = bounds(target["bare_" + typ])
            if side == "N":
                assert lo > (0.282 if typ == "loss" else 0.300) + 0.00001
            else:
                assert hi < (-0.019 if typ == "loss" else -0.021) - 0.00001
        assert (
            bounds(target["pure_joint"])[0] - 4e-8 > (105 if side == "N" else 33) / 1e6
        )
        if side == "N":
            diff = np.array(target["pure_joint"]) - target["mixed_joint"]
            assert bounds(diff)[0] - 8e-8 > 1.9e-6
