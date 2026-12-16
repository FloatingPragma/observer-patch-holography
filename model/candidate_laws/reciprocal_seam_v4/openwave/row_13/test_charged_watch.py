"""Check the first-charge compression against native generators with live uppers."""

import json
from math import pi

import numpy as np
from scipy.linalg import expm

from ...dynamics import CHARGE_THIRDS, Sector
from . import charged_watch as watch


def test_full_guide_certificate():
    data = watch.receipt()
    assert data == json.loads(watch.OUT.read_bytes())
    assert data["terminal_half"]["earlier_floor_1e12"] > 499990000
    assert data["terminal_half"]["meeting_floor_1e12"] > 62400
    assert max(data["tail_ceiling_1e14"].values()) < 1000
    names, slots, _ = watch.packet.work_order.chart()
    assert len(names) == 456
    for start, end in watch.STRIPS:
        cut = start + 70
        for t in range(7):
            left = start + int(slots[start - 1] == t)
            right = end - int(slots[end] == t)
            assert slots[left - 1] != t and slots[right] != t
            assert min(cut + 2 - left, right + 1 - cut) >= 70
            assert min(cut + 1 - 16, 445 - cut) >= 70
    assert watch.left_edge(slots, 446, 1459) == 17
    assert watch.left_edge(slots, 446, 1460) == 16


def test_control_support_and_direct_walk():
    _, slots, _ = watch.packet.work_order.chart()
    backward = {i for i in range(17)}
    for t in reversed(range(watch.PILOT)):
        for j in np.flatnonzero(slots == t % 7):
            if {j, j + 1} & backward:
                backward.update((j, j + 1))
    assert max(backward) == 264 < 448
    for rate in (0, -1, -9, 5, -27):
        x = np.zeros(456, complex)
        x[158] = 1
        b = rate / 108
        w = expm(-1j * (np.diag([0, b]) + pi / 4 * np.array([[1, -1], [-1, 1]])))
        phase = np.exp(-1j * b * np.arange(456))
        for t in range(watch.PILOT):
            ids = np.flatnonzero(slots == t % 7)
            x[ids], x[ids + 1] = w @ np.stack((x[ids], x[ids + 1]))
            x *= phase
            x[ids + 1] *= np.exp(1j * b)
        hit = np.linalg.norm(x[:17]) ** 2
        if rate:
            assert hit < watch.LOSS * (watch.PILOT + 1)
        else:
            assert abs(hit - float(watch.neutral(slots))) < 1e-12
            assert hit > 0.40584


def test_nonmeeting_compression_includes_all_neutral_orders():
    names = watch.packet.work_order.chart()[0][156:162]
    edges = list(zip(names[:-1], names[1:], strict=True))
    labels = [4, 0, 1, 4, 5, 0]
    tag = np.exp(0.2j * np.arange(6) ** 2) / np.sqrt(6)
    q = np.outer(tag, tag.conj())
    for entry in (0, -3):
        field = entry + np.cumsum([CHARGE_THIRDS[i] for i in labels])[:-1]
        sector = Sector(edges, dict(zip(names, labels, strict=True)), field)
        rows = np.array(
            [[w[sector.owners.index(i)] for i in names] for w in sector.words]
        )
        first = ((rows == 1) | (rows == 5)).argmax(axis=1)
        ix = np.arange(len(rows))
        letter = rows[ix, first]
        rank = np.sum((np.arange(6) < first[:, None]) & (rows == 4), axis=1)
        assert set(rank) == {0, 1, 2}
        rest = rows.copy()
        rest[ix, first] = 0
        match = np.column_stack((rest, letter, rank))
        same = np.all(match[:, None] == match[None, :], axis=-1)
        whole = q[np.ix_(first, first)] * same
        cross = 0
        for active in ([0, 2, 4], [1, 3]):
            u = expm(-1j * sector._generator(active))
            difference = u.conj().T @ whole @ u
            for c in (1, 5):
                slope = entry**2 - (entry + CHARGE_THIRDS[c]) ** 2
                h = np.diag(slope * np.arange(6) / 108)
                for i in active:
                    h[i : i + 2, i : i + 2] += pi / 4 * np.array([[1, -1], [-1, 1]])
                w = expm(-1j * h)
                free = w.conj().T @ q @ w
                difference -= free[np.ix_(first, first)] * same * (letter == c)
            collision = np.zeros(len(ix), bool)
            for j in active:
                collision |= ((first == j) & (rows[:, j + 1] != 0)) | (
                    (first == j + 1) & (rows[:, j] != 0)
                )
            assert abs(difference[np.ix_(~collision, ~collision)]).max() < 2e-13
            cross = max(cross, abs(difference[np.ix_(collision, ~collision)]).max())
        assert (
            cross > 0.01
        )  # Dropping interference would invalidate a linear meeting bound.


def test_charged_front_with_live_follower():
    names, slots, _ = watch.packet.work_order.chart()
    names = names[439:448]
    links = list(zip(names[:-1], names[1:], strict=True))
    for entry in (0, -3):
        labels = [0] * 7 + [1, 5]
        field = entry + np.cumsum([CHARGE_THIRDS[i] for i in labels])[:-1]
        sector = Sector(links, dict(zip(names, labels, strict=True)), field)
        rows = np.array(
            [[w[sector.owners.index(i)] for i in names] for w in sector.words]
        )
        launch = np.array([labels, labels[:-2] + [5, 1]])
        x = np.all(rows[:, None, :] == launch[None, :, :], axis=2).astype(complex)
        turns = [
            expm(-1j * sector._generator(np.flatnonzero(slots[439:447] == t).tolist()))
            for t in range(7)
        ]
        for t in range(24):
            x = turns[t % 7] @ x
            if t + 1 not in (17, 18, 23, 24):
                continue
            d = 6 if t + 1 <= 18 else 7
            for j, q in enumerate((1, -3)):
                hits = rows[:, 7 - d] == (1, 5)[j]
                if t + 1 in (17, 23):
                    assert np.linalg.norm(x[hits]) < 1e-14
                    continue
                w = np.hypot(pi / 4, (entry**2 - (entry + q) ** 2) / 216)
                expected = (pi / 4 * np.sin(w) / w) ** (2 * d)
                assert abs(np.linalg.norm(x[hits, j]) ** 2 - expected) < 1e-13
                assert np.linalg.norm(x[hits, 1 - j]) < 1e-14
                accepted = hits & np.all(rows[:, 8 - d : 5] == 0, axis=1)
                assert (
                    np.linalg.norm(x[accepted, j]) ** 2
                    >= (1 if d == 6 else 7 / 8) * expected - 1e-13
                )
