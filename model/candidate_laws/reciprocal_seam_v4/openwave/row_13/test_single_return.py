"""Verify the terminal projector, actual exchange factors and signed lag bounds."""

import json

from flint import ctx
import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import single_return as m


def test_recompute_caps():
    assert json.loads(json.dumps(m.read())) == json.loads(m.OUT.read_bytes())


def test_all_admissible_layouts_and_g_sectors():
    # Independent field sum over four constant segments. Exhaust both
    # sides and all charge orders. Outside the position-only window one
    # active G block can still contribute after a sharp price read.
    for shift in (0, 1):
        left, right = m.layouts(shift)
        r0 = 5605 - 7 * shift
        claims = {(x, y, z, 2 - lc): c for (x, y, z, lc), c in left.items()}
        claims.update({(x, y, z, 1 - lc): c for (z, x, y, lc), c in right.items()})
        claims[(4 + shift, 5 + shift, 105 + shift, 2)] = 3
        assert claims[(28 + shift, 141 + shift, 142 + shift, 1)] == 0
        assert len(claims) == 56 + 6 * shift
        for order in range(3):
            f = -3 + np.cumsum(np.where(np.arange(3) == order, -3, 1))

            def charge(x, y, z):
                return (
                    9 * (x - 4)
                    + f[0] ** 2 * (y - x)
                    + f[1] ** 2 * (z - y)
                    + 16 * (449 - z)
                )

            for side in range(2):
                x, y = np.triu_indices(445, 100)
                x += 4 + side
                y += 4 + side
                q = np.array([x, y, y + 1] if side == 0 else [x - 1, x, y])
                costs = charge(*q) - r0
                for k in np.flatnonzero(abs(costs) <= 3):
                    assert claims[(*q[:, k], order)] <= abs(costs[k])
                # Any candidate touching G and near enough for its exchange
                # to matter has a single positive in 45 or 46.
                live = np.any((q == 45) | (q == 46), axis=0)
                for k in np.flatnonzero(live & (abs(costs) <= 215)):
                    x, y, z = q[:, k]
                    assert x in (45, 46) and order != 0
                    bias = (
                        np.diag([charge(45, y, z), charge(46, y, z)]) - np.eye(2) * r0
                    )
                    energies = np.linalg.eigvalsh(
                        bias + 27 * np.pi * np.array([[1, -1], [-1, 1]])
                    )
                    if min(abs(energies)) <= 3:
                        for i in (45, 46):
                            assert 0 < claims[(i, y, z, order)] <= min(abs(energies))
    assert abs(m.active(-172)[1] - 0.18283672) < 1e-8


def test_pair_gates_vs_registered_sector():
    holders, slots, _ = m.le.r.fg.launch.work_order.chart()
    for start, entry in [(146, -2), (345, -3)]:
        path = holders[start : start + 7]
        labels = dict.fromkeys(path, 0)
        labels[path[0]], labels[path[1]] = 5, 1
        sector = Sector(
            list(zip(path[:-1], path[1:], strict=True)),
            labels,
            [entry - 3] + [entry - 2] * 5,
        )
        with ctx.workdps(50):
            positions, ops = m.pair_panel(start, start + 6, slots, entry)
        keys = []
        for word in sector.words:
            occupied = [
                (j + start, word[sector.owners.index(h)])
                for j, h in enumerate(path)
                if word[sector.owners.index(h)]
            ]
            (x, u), (y, _) = occupied
            keys.append((x, y, int(u == 5)))
        idx = [keys.index(tuple(row)) for row in positions]
        base = (entry - 2) ** 2 * 6 + (entry**2 - (entry - 2) ** 2) * (221 - start)
        for j, (op, _) in enumerate(ops):
            h = sector._generator(np.flatnonzero(slots[start : start + 6] == j))
            u = expm(-1j * (h - np.eye(len(h)) * base / 108))
            np.testing.assert_allclose(
                op.toarray(), u[np.ix_(idx, idx)], atol=1e-13, rtol=0
            )
