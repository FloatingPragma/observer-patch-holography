"""Check the middle-position blocks with the actual three-rank generators."""

import json
from math import pi

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import escort_bound as ex


def test_mask_enclosures_and_charge_control():
    assert json.loads(ex.OUT.read_bytes()) == ex.receipt()
    holders, times, _ = ex.packet.work_order.chart()
    assert len(holders) == 456
    for b, target in ((5, 0), (0, 0.105625670)):
        j = np.arange(4, 450)
        phase = np.exp(-1j * b * (j - 220) / 108)
        block = expm(
            -1j * (np.diag([0, b / 108]) + pi / 4 * np.array([[1, -1], [-1, 1]]))
        )
        v = np.zeros(len(j), complex)
        v[j == 220] = 1
        for t in range(840):
            k = np.flatnonzero(times[4:449] == t % 7)
            v[k], v[k + 1] = block @ np.stack([v[k], v[k + 1]])
            v *= phase
            v[k + 1] *= np.exp(1j * b / 108)
        assert abs(sum(abs(v[j <= 100]) ** 2) - target) < 1e-9


def test_one_rank_operator_change_requires_an_active_middle_link():
    # A dense one-rank test allows interference between touching and
    # separated inputs. The rest of the two-rank motion cancels.
    holders, slots, _ = ex.packet.work_order.chart()
    names = holders[218:224]
    path = list(zip(names[:-1], names[1:], strict=True))
    trial = Sector(
        path, dict(zip(names, [0, 0, 1, 5, 2, 0], strict=True)), [-3, -3, -2, -5, -4]
    )
    cols = [[word[trial.owners.index(x)] for x in names] for word in trial.words]
    j = np.arange(6)
    for rev in (False, True):
        layout = [row[::-1] if rev else row for row in cols]
        x, y, z = np.array([np.flatnonzero(row) for row in layout]).T
        label = np.array([row[p] for row, p in zip(layout, x, strict=True)])
        others = np.array(
            [
                tuple(row[s] for s in (q, r))
                for row, q, r in zip(layout, y, z, strict=True)
            ]
        )
        same = (
            np.equal.outer(y, y)
            & np.equal.outer(z, z)
            & np.equal.outer(label, label)
            & np.all(others[:, None, :] == others[None, :, :], axis=-1)
        )
        test = np.exp(1j * j * j / 3) / np.sqrt(6)
        effect = np.outer(test, test.conj())
        whole = effect[x[:, None], x] * same
        slopes = {5: 15, 1: -9, 2: -9} if rev else {5: -27, 1: 5, 2: 5}
        passed = False
        for t in range(7):
            contacts = np.flatnonzero(slots[218:223] == t)
            u = expm(-1j * trial._generator(contacts))
            actual = u.conj().T @ whole @ u
            indices = 4 - contacts if rev else contacts
            group = np.full(len(cols), -1)
            for i in indices:
                group[(y == i) | (y == i + 1)] = i
            expected = np.zeros_like(whole)
            for a, b in slopes.items():
                h = np.diag(j * b / 108)
                for i in indices:
                    h[i : i + 2, i : i + 2] += pi / 4 * np.array([[1, -1], [-1, 1]])
                w = expm(-1j * h)
                expected += (
                    (w.conj().T @ effect @ w)[x[:, None], x] * same * (label == a)
                )
            diff = actual - expected
            assert (
                np.max(abs(diff[(group[:, None] != group) | (group[:, None] < 0)]))
                < 2e-14
            )
            hit = np.isin(x, indices) & (x + 1 == y)
            assert np.max(abs(diff[np.ix_(~hit, ~hit)])) < 2e-14
            passed |= bool(np.max(abs(diff[np.ix_(hit, ~hit)]), initial=0) > 0.001)
        assert passed
