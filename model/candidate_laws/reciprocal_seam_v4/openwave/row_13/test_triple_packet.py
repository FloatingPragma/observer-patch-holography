"""Check the actual price, first two comparisons and the mode recurrence."""

import json
from math import pi

from flint import ctx
import numpy as np
from scipy.linalg import expm

from . import triple_packet as p


def rungs(sites):
    # Directly add every electric square on mobile links 4..448.
    x = np.zeros(450, int)
    x[list(sites)] = (1, -3, 1)
    return sum((-3 + x.cumsum()[4:449]) ** 2)


def active(sites, slots, mark):
    links = {k for x in sites for k in (x - 1, x) if slots[k] == mark}
    return sorted(links)


def test_sharp_prices_and_second_switch():
    _, slots, _ = p.work_order.chart()
    for sites, value in (
        (p.CLOSE, 5605),
        (p.MATCH, 5605),
        (p.CHEAP, 5600),
        (p.SHIFT, 5598),
        (p.TWIN, 5598),
    ):
        assert rungs(sites) == value
        assert not active(sites, slots, 6)
        assert len(active(sites, slots, 0)) == 1
        if sites in (p.MATCH, p.CHEAP):
            x, y, z = sites
            assert active(sites, slots, 0) == [z]
            assert rungs((x, y, z + 1)) - value == 9
            h = np.diag([0, 9 / 108]) + pi / 4 * np.array([[1, -1], [-1, 1]])
            assert abs(abs(expm(-1j * h)[1, 0]) ** 2 - 0.5) < 0.001
        assert value == 5601 + sum(
            (x - 221) * d for x, d in zip(sites, p.SLOPES, strict=True)
        )

    after = []
    for sites in (p.SHIFT, p.TWIN):
        x, y, z = sites
        assert active(sites, slots, 0) == [x - 1]
        moved = (x - 1, y, z)
        assert rungs(moved) == 5593
        h = np.diag([rungs(sites), rungs(moved)]) / 108 + (pi / 4) * np.array(
            [[1, -1], [-1, 1]]
        )
        state = expm(-1j * h)[:, 0]
        assert abs(abs(state[1]) ** 2 - 0.5) < 0.001
        # No B link connects the two A outcomes. Every active nonempty
        # bond carries different labels and contributes pi/4 to the mean.
        assert slots[x - 1] != 1
        after.append(
            abs(state) ** 2
            @ [
                rungs(s) / 108 + len(active(s, slots, 1)) * pi / 4
                for s in (sites, moved)
            ]
        )
    assert abs(after[0] - after[1] - pi / 4) < 1e-12


def test_one_rank_full_calendar():
    # Ordinary two-site exponentials on all enrolled links, restoring waits.
    _, slots, _ = p.work_order.chart()
    places = np.arange(4, 450)
    with ctx.workdps(180):
        for rate, width, home in zip(p.SLOPES, p.BOXES, p.TWIN, strict=True):
            b = rate / 108
            phase = np.exp(-1j * b * (places - 221))
            pair = expm(
                -1j * (np.diag([0, b]) + (pi / 4) * np.array([[1, -1], [-1, 1]]))
            )
            for offset in (-29, 0, 29):
                d = width - abs(offset)
                center = home + offset
                v, err = p.mode(rate, d, center, slots)
                z = np.zeros(len(places), complex)
                z[abs(places - center) <= d] = list(map(complex, v))
                target = -1j * np.exp(-7j * b * (center - 221)) * z
                for k in range(7):
                    ids = np.flatnonzero(slots[4:449] == k)
                    live = np.stack((ids, ids + 1))
                    changed = pair @ z[live] * phase[ids]
                    z *= phase
                    z[live] = changed
                assert np.linalg.norm(z - target) < float(err) + 2e-13


def test_receipt_and_support():
    run = p.read()
    assert run == json.loads(p.OUT.read_text())
    for name in ("same", "lower", "twin"):
        x = np.array(run[name]["sites"])
        d = np.array(p.BOXES)
        assert min(x - d) > 4 and max(x + d) < 449
        assert np.all(np.diff(x) - d[:-1] - d[1:] >= 2)
        assert np.all(np.diff(x) - 40 >= 80)
        p.check(run[name]["rank_bounds"])


def test_sharp_early_returns_and_late_enclosures():
    _, slots, _ = p.work_order.chart()
    receipt = json.loads(p.OUT.read_text())
    for name in ("same", "lower", "twin"):
        row = receipt[name]
        bounds = row["return_bounds"]
        assert (
            bounds["679"][0] > 0.9829 * p.SCALE
            and bounds["693"][1] < 0.000043 * p.SCALE
        )
        assert (
            bounds["331149"][0] > 0.996 * p.SCALE
            and bounds["331163"][1] < 0.000054 * p.SCALE
        )
        probability = np.ones(693)
        missed = 0.0
        # Separate fresh launches, using exact local matrix exponentials.
        # Guard every attempted exit and compare the independently computed
        # 99-sweep return. Before write 15 no guard is reachable.
        for rate, d, x in zip(p.SLOPES, p.BOXES, row["sites"], strict=True):
            b = rate / 108
            phase = np.exp(-1j * b * np.arange(-d, d + 1))
            pair = expm(
                -1j * (np.diag([0, b]) + (pi / 4) * np.array([[1, -1], [-1, 1]]))
            )
            v = np.zeros(2 * d + 1, complex)
            v[d] = 1
            for i in range(len(probability)):
                if slots[x - d - 1] == i % 7:
                    missed += 2 * abs(v[0])
                if slots[x + d] == i % 7:
                    missed += 2 * abs(v[-1])
                idx = np.flatnonzero(slots[x - d : x + d] == i % 7)
                mask = np.stack((idx, idx + 1))
                out = pair @ v[mask] * phase[idx]
                v *= phase
                v[mask] = out
                probability[i] *= abs(v[d]) ** 2
        assert missed < 1e-5
        for t in (7, 14, 679, 693):
            lo, hi = bounds[str(t)]
            assert lo < p.SCALE * probability[t - 1] < hi
