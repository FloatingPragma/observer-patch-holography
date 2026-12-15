"""Check the dimensional ambiguity and distinguish it with the direct recoil records."""

import numpy as np
import pytest
from scipy.linalg import expm

from .. import guide
from . import plane as p, read, spatial


@pytest.mark.parametrize("side", [1, -1])
def test_two_guides_alias_on_both_original_settings(side):
    n = 8
    for word in ([0, 0, 1], [1, 1, 1]):
        a, b = [p.release(n, side, word, folded) for folded in (False, True)]
        np.testing.assert_allclose(a[0], b[0], atol=1e-13)
        np.testing.assert_allclose(a[1], b[1], atol=1e-13)

    h = guide.matrix(n)
    v = np.linalg.eigh(h)[1][:, :2*n]
    u = spatial.ports(n, side)[0]
    for folded in (False, True):
        # A-B+C folds to the third axis. Compare direct density propagation.
        signal, cost = p.release(n, side, [1, -1, 1], folded)
        k = np.pi/1024*np.array([0, 0, 1] if folded else [1, -1, 1])
        moved = spatial.spatial(n, k, spatial.SLOPE)
        w = np.linalg.eigh(moved)[1][:, :2*n]
        for flag in (0, 1):
            start = v @ v.conj().T + flag*side*np.outer(u, u)
            other = w @ w.conj().T
            before = np.trace(h @ start + moved @ other)
            after = np.trace(moved @ start + h @ other)
            assert abs(cost[flag]-(after-before)) < 1e-12
            for j in (1, 2):
                turn = expm(-1j*256*j*moved)
                out = turn @ start @ turn.conj().T
                assert abs(u @ out @ u-signal[j-1, flag]) < 1e-11


def test_rank_is_required_and_attained():
    rows, counts = p.replay()
    assert len(rows) == 8
    y2 = (np.pi/4*spatial.SLOPE)**2
    for i, (row, raw) in enumerate(zip(rows, counts, strict=True)):
        folded = row["folded"]
        assert row["required"] == (2 if folded else 3)
        assert row["radius"] < 2.2e-6
        g = y2*(np.array([[.5, .5, 0], [.5, .5, 0], [0, 0, 1]]) if folded else np.eye(3))
        assert np.all(abs(row["gram"]-g) <= row["widths"])
        for word, trial in zip(p.SETTINGS, raw["six"], strict=True):
            (lo, hi), _ = p.responses(trial, row["side"], 2**row["n"])
            assert lo <= word @ g @ word <= hi
        a, b = row["response_volume"]
        assert a <= (0 if folded else y2**1.5) <= b
        assert all(row[k]["common_price"] for k in ("held", "broken", "separating"))
        assert row["held"]["match"] and row["separating"]["match"]
        assert not row["broken"]["match"]
        other = rows[i ^ 1]
        assert read.intersects(row["held"]["squared"], other["held"]["predicted"])
        assert not read.intersects(row["separating"]["squared"], other["separating"]["predicted"])
        assert len(raw["bills"]) == 9
        assert np.min(raw["bills"]) > 0


def test_unresolved_and_incomplete():
    with pytest.raises(read.Unresolved):
        p.responses(np.tile([2**50, 2**49], (2, 2, 1)), 1, 256)
    with pytest.raises(ValueError):
        p.polarize([(0., 1.)]*5)
