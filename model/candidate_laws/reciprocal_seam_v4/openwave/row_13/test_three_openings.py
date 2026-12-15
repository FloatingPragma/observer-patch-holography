"""Check support, prices, all three free visits and the delayed tag penalty."""

from itertools import product
from math import pi
from functools import lru_cache
import json

from flint import ctx
import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import expm_multiply

from . import three_openings as t


def controls(region, slots, rank, slope):
    if rank in (3, 4):
        return (region == region[-1 if rank == 3 else 0]).astype(complex)
    n = len(region)
    h = np.zeros((n, n), complex)
    u = np.eye(n)
    for turn in (1, 2, 3):
        dest = np.arange(n)
        for j, site in enumerate(region[:-1]):
            if slots[site] == turn:
                dest[j], dest[j + 1] = j + 1, j
        c = np.diag(slope * (region - region[0]) / 108) + pi / 4 * (
            np.eye(n) - np.eye(n)[dest]
        )
        h += t.TRIAL[turn - 1] / t.SCALE * (u.conj().T @ c @ u)
        u = expm(-1j * c) @ u
    y = np.linalg.eigh(h)[1][:, 0]
    y = y * np.conj(y[0]) / abs(y[0])
    y = np.round(y, 8)
    return y / np.linalg.norm(y)


def replay(k, slots):
    boundaries = np.r_[0, np.flatnonzero(slots >= 4) + 1, 456]
    j = np.flatnonzero(boundaries == k + 1)[0]
    intervals = [
        np.arange(boundaries[i], boundaries[i + 1]) for i in range(j - 4, j + 4)
    ]
    assert intervals[0][0] > 47 and intervals[-1][-1] < 446
    assert np.min(slots[45:48]) > 3
    p = np.array(list(product(*intervals)))
    left, right = p.min(), p.max()
    points = np.arange(left, right + 1)
    slopes = [-1, -3, 3, 1, -1, -3, 3, 1]
    v = np.ones(1)
    for i, reg in enumerate(intervals):
        v = np.kron(v, controls(reg, slots, i, slopes[i]))
    assert np.max(np.abs(v[p[:, 3] + 1 != p[:, 4]])) < 1e-15

    # Rebuild the electric term for all four possible line assignments.
    for a, b in product([1, 2], [5, 6]):
        w = np.zeros((len(p), len(points)), int)
        labels = np.ones(8, int)
        labels[[a, b]] = -3
        w[np.arange(len(w))[:, None], p - left] = labels
        raw = np.cumsum(w, axis=1) ** 2
        assert np.array_equal(raw.sum(1), p @ slopes)
    # Full word generators from active edges of the charge support.
    cost, hits = [], []
    stride = 1
    strides = []
    for reg in reversed(intervals):
        strides.insert(0, stride)
        stride *= len(reg)
    ids = np.arange(len(p))
    assert np.array_equal((p - p[0]) @ strides, ids)
    for turn in range(1, 4):
        h = diags(raw.sum(1) / 108)
        for site in range(left, right):
            if slots[site] == turn:
                q = np.where(p == site, p + 1, np.where(p == site + 1, p - 1, p))
                dest = (q - p[0]) @ strides
                assert np.array_equal(p[dest], q)
                swap = csr_matrix(
                    (np.ones(len(p)), (ids, dest)), shape=(len(p), len(p))
                )
                h += pi / 4 * (diags(np.ones(len(p))) - swap)
        cost.append(np.vdot(v, h @ v).real)
        v = expm_multiply(-1j * h, v)
        assert abs(np.vdot(v, v) - 1) < 1e-12
        hits.append(np.linalg.norm(v[p[:, 3] + 1 < p[:, 4]]) ** 2)
    collides = (p[:, 3] + 1 == p[:, 4]) & (slots[p[:, 3]] == 4)
    return cost, hits, 1 - 4 / 9 * np.linalg.norm(v[collides]) ** 2


def test_trial_and_stops():
    _, slots = t.f.n.chart()
    got = t.report()
    assert got == json.loads(t.OUT.read_bytes())
    w = np.array(t.WEIGHTS) / 10**7
    rows = [replay(k, slots) for k in t.CENTRES]
    cost, hits, tag = map(np.array, zip(*rows, strict=True))
    for v, key in (
        (cost, "branch_prices"),
        (w @ cost, "prices"),
        (w @ hits, "open"),
        (w @ tag, "tags_D"),
    ):
        np.testing.assert_allclose(v, np.array(got[key]) / t.UNIT, rtol=0, atol=1e-9)
    assert np.max(w @ cost) < 0.86 and 0.86 + 0.006 + 0.006 < 0.873
    assert (w @ hits)[-1] > 0.6362488
    assert 0.9188407 < w @ tag < 0.9188408


def test_ordered_minima():
    # Independent recursion on distinct intervals. Check the exact integer
    # bills including skipped intervals and the arbitrary outer endpoints.
    _, slots = t.f.n.chart()
    walls = [0, *map(int, np.flatnonzero(slots >= 4) + 1), 456]
    assert len(walls) == 67
    with ctx.workprec(128):
        low = {}
        for a, b in product(range(4), range(4, 8)):
            q = [1] * 8
            q[a] = q[b] = -3
            fees = []
            for j in range(8):
                z = sum(q[:j]) ** 2 - sum(q[: j + 1]) ** 2
                side = -1 if j == 3 else int(j == 4)
                fees.append(
                    [
                        t.bound(z, tuple(slots[x : y - 1]), side)
                        + sum(t.DUAL) * 100 * x * z
                        for x, y in zip(walls, walls[1:])
                    ]
                )

            @lru_cache(maxsize=None)
            def prior(rank, end, step):
                if rank in (-1, 8):
                    return 0
                options = (
                    range(rank, end) if step == -1 else range(end + 1, 66 - (7 - rank))
                )
                return min(fees[rank][i] + prior(rank + step, i, step) for i in options)

            for j in range(3, 62):
                k = walls[j + 1] - 1
                motions = np.count_nonzero(slots[[k - 1, k + 1]] < 4)
                key = (
                    "lower" if motions == 2 and (q[3] < 0 or q[4] < 0) else str(motions)
                )
                value = (
                    prior(2, j, -1) + fees[3][j] + fees[4][j + 1] + prior(5, j + 1, 1)
                )
                low[key] = min(value, low.get(key, value))
    proof = json.loads(t.OUT.read_bytes())["proof"]
    assert low == proof["floors"]
    p = t.f.transfer(1)
    cap = 0.86 * sum(t.DUAL) / t.SCALE
    for key, units in low.items():
        opening = {"0": 0, "1": p, "2": 2 * p - p**2, "lower": 2 * p - p**2}[key]
        cost = units / proof["denominator"]
        loss = 1 / 9 if key == "2" else 0
        assert opening <= cost + 0.032879
        assert opening <= 0.5 + (cost - 0.467) / 2 + 1.125 * loss
    assert cap + 0.032879 < 0.6362495
    assert 0.5 + (cap - 0.467) / 2 < 0.5682
    assert (0.6362488 - 0.5682) / 1.125 > 0.0604


def test_ordered_tag_and_five_terminal_pairings():
    """The two determinant tags cannot supply the earlier three even signs."""
    _, slots = t.f.n.chart()
    boundaries = t.cuts(slots)
    assert min(slots[45:48]) > 3
    for k in t.CENTRES:
        i = boundaries.index(k + 1)
        # Upper always first. The eight charged ranks cannot pass each other.
        assert 47 < boundaries[i - 4]
        for start, stop in zip(boundaries[i - 4 : i + 4], boundaries[i - 3 : i + 5]):
            assert all(turn <= 3 for turn in slots[start : stop - 1])
            assert slots[start - 1] > 3 and slots[stop - 1] > 3
    for a, b in product((2, 3), (6, 7)):
        charge = np.ones(9, dtype=int)
        charge[0] = 0
        charge[[a, b]] = -3
        assert sum(charge) == 0 and charge[4] == 1
        # If charge counts pass, the first signs asked are always 12,34,56.
        if all(np.count_nonzero(row == 1) == 2 for row in charge.reshape(3, 3)):
            assert a == 3

    # Full three-colour tensor. The factor 2 in every even projector is
    # restored by dividing by eight in the joint expectation.
    determinant = np.zeros((3,) * 3, int)
    for i, j, k in product(range(3), repeat=3):
        determinant[i, j, k] = (j - i) * (k - i) * (k - j) // 2
    tags = np.multiply.outer(determinant, determinant)
    assert np.sum(tags * tags) == 36
    rows = ("123456", "132546", "142635", "152436", "162345")
    numerators = []
    for row in rows:
        z = tags
        for i, j in zip(row[::2], row[1::2], strict=True):
            z = z + z.swapaxes(int(i) - 1, int(j) - 1)
        numerators.append(np.sum(tags * z))
    assert numerators == [0, 0, 144, 144, 0]
    assert sum(numerators) == 36 * 8  # uniform row probability 1/5
