"""Global electric squares and sparse propagation on all allowed charge words."""

from itertools import product
import json
from math import pi
import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import expm_multiply

from . import two_openings as t


def replay(k, slots, arm):
    regions = t.regions(k, slots)
    p = np.array(list(product(*regions)))
    assert np.all(np.diff(p, axis=1) > 0)
    assert (p[:, 0] > 47).all() and (p[:, -1] < 446).all()
    # Put one upper uniformly on 46 or 47. Neither can move on A or B.
    assert min(slots[45:48]) > 2
    lo, hi = p.min(), p.max()
    assert slots[lo - 1] > 2 and slots[hi] > 2
    words = np.zeros((len(p), hi - lo + 1), int)
    words[np.arange(len(p))[:, None], p - lo] = [1, -3, 1, 1, 1, 1, -3, 1]
    assert not words.sum(1).any()
    label = {tuple(x): i for i, x in enumerate(p)}
    assert len(label) == len(p)
    h = (np.cumsum(words, axis=1) ** 2).sum(1) / 108
    costs = [diags(h) for _ in range(2)]
    for site in range(lo, hi):
        m = slots[site] - 1
        if m >= 2:
            continue
        target = np.where(p == site, p + 1, np.where(p == site + 1, p - 1, p))
        dest = [label[tuple(q)] for q in target]
        swap = csr_matrix(
            (np.ones(len(p)), (np.arange(len(p)), dest)), shape=(len(p),) * 2
        )
        costs[m] -= (pi / 4) * (swap - diags(np.ones(len(p))))
    gap = p[:, 4] - p[:, 3] - 1
    centre = (p[:, 3] == k) & (p[:, 4] == k + 1)
    x = centre.astype(complex) / np.sqrt(centre.sum())
    prices = []
    openings = []
    for c in costs:
        prices.append(np.vdot(x, c @ x).real)
        x = expm_multiply(-1j * c, x)
        assert abs(np.vdot(x, x) - 1) < 3e-13
        openings.append(np.linalg.norm(x[gap > 0]) ** 2)
    np.testing.assert_allclose(prices, np.array(arm[2:4]) / t.UNIT, atol=1e-9, rtol=0)
    # A C contact is the only possible next loss of the ordinal colour tags.
    on_c = (gap == 0) & (slots[p[:, 3]] == 3)
    tags_c = 1 - 4 / 9 * np.linalg.norm(x[on_c]) ** 2
    return np.array([*prices, *openings, np.linalg.norm(x[gap >= 2]) ** 2, tags_c])


def test_recorded_intervals_and_free_flight():
    _, slots = t.f.n.chart()
    src = json.loads(t.OUT.read_bytes())
    assert src == t.report()
    intervals = set()
    for ks, row in zip(t.BRANCHES, src["lines"], strict=True):
        records = []
        for index, k in enumerate(ks):
            regs = t.regions(k, slots)
            assert regs[3][-1] == k and regs[4][0] == k + 1
            unique = tuple(x[0] for x in regs)
            assert unique not in intervals
            intervals.add(unique)
            assert slots[k] > 2
            assert (slots[k] == 3) == (index > 0)
            assert (
                sorted(int(j) for j in slots[[k - 1, k + 1]] if j <= 2)
                == [[1], [2], [1, 2]][index]
            )
            rec = replay(k, slots, row["arms"][index])
            records.append(rec)
        mean = np.array([0.3, 0.3, 0.4]) @ records
        np.testing.assert_allclose(
            mean, np.array(row["simple"]) / t.UNIT, atol=1e-9, rtol=0
        )
        assert max(mean[:2]) + 0.006 + 0.020 < 0.873
        assert mean[3] > 0.599996 and mean[4] > 0.099998
        assert 0.88888 < mean[5] < 0.88889


def test_bounded_family():
    for i, row in enumerate(json.loads(t.OUT.read_bytes())["lines"]):
        arms = np.array(row["arms"]) / t.UNIT
        assert min(arms[:, 1]) > 0.998
        weights = np.array(t.MILLIONTHS[i]) / 10**6
        np.testing.assert_allclose(
            weights @ arms[:, 4:],
            np.array(row["tuned"][:2]) / t.UNIT,
            atol=2e-9,
            rtol=0,
        )
        assert max(row["tuned"][:2]) / t.UNIT < 0.860
        s = min(arms[:2, 0]) - 1e-9
        d = arms[2, 0] - 1e-9
        p = t.f.transfer(1)
        upper = p + p * (1 - p) * (0.86 - s) / (d - s)
        achieved = row["tuned"][3] / t.UNIT
        assert 0.613173 < achieved < upper < achieved + 1e-6
        assert abs(row["upper"] / t.UNIT - upper) < 2e-9
