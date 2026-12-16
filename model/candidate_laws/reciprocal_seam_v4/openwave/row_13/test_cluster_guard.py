"""Independent field, support and spectator checks on the free three-charge bound."""

import json
from fractions import Fraction as Q
from math import pi

import numpy as np
from scipy.linalg import expm

from ...dynamics import CHARGE_THIRDS, Sector
from . import cluster_guard as guard


def slopes(word):
    f, result = -3, []
    for letter in word:
        h = f + CHARGE_THIRDS[letter]
        result.append(f * f - h * h)
        f = h
    return tuple(result)


def test_certificate_and_margins():
    data = guard.receipt()
    saved = json.loads(guard.OUT.read_text())
    read = data.pop("CLC_even_odd")
    expected = saved.pop("CLC_even_odd")
    assert data == saved
    for key in read:
        np.testing.assert_allclose(read[key], expected[key], atol=1.1e-5, rtol=0)
    assert min(read["rms_98_rungs"]) > 133
    assert max(read["max_G_rms_rungs"]) < 78
    assert min(read["G98_over_one"]) > 0.14
    # Independent consequences of the label convention and the no-work ray e=0.
    for word in ((5, 1, 2), (1, 5, 2), (1, 2, 5)):
        a, b, c = slopes(word)
        assert abs(a) + abs(b) + abs(c) <= 47
        for left in (True, False):
            lone = word[2 if left else 0]
            ratio = -Q(a + b, c) if left else -Q(b + c, a)
            assert ratio > 0 and ratio != 1
            sign = 1 if (ratio > 1) == left else -1
            weight = Q(3, 2) if sign > 0 else Q(17, 8)
            margin = ratio * weight - 1 if lone == 5 else ratio - weight
            side = "left" if left else "right"
            assert (
                Q(data["electric_margins"][side + ("_CC" if lone == 5 else "_LC")])
                == margin
            )
            # With no charge weighting an encounter of the two C's can dominate.
            assert (ratio < 1) == (lone == 5)
    assert 17 * 5.1e-8 < 1e-6
    assert 4 * 0.000301 < 0.002
    assert 0.002 + 50000 * (1e-6 + 8.95e-6) < 0.5


def test_directed_mark_and_matched_price_control():
    _, slots, _ = guard.packet.work_order.chart()
    assert np.flatnonzero(slots[4:449] == 6).tolist() == [41]
    for k in range(-217, 228):
        if k >= 120:
            assert not guard.watch(-216, k, k + 1, k) or k > 120
            assert guard.watch(-215, k, k + 1, k)
        elif k + 1 <= -120:
            assert not guard.watch(k, k + 1, 216, k) or k < -121
            assert guard.watch(k, k + 1, 215, k)
        else:
            assert max(abs(k), abs(k + 1)) <= 120

    def price(pos):
        labels = dict(zip(pos, (1, 5, 2), strict=True))
        assert set(pos).isdisjoint((-176, -175))
        f, p = -3, 0
        for k in range(-217, 228):
            f += CHARGE_THIRDS[labels.get(k, 0)]
            p += f * f
        return p

    compact = (-1, 0, 1)
    first, second = (-201, 100, 101), (-101, -100, 201)
    assert price(compact) == 5605
    assert 17 * price(first) + 11 * price(second) == 28 * price(compact)
    assert all(sum(p) == 0 and max(map(abs, p)) >= 194 for p in (first, second))


def test_core_flight_terminal_and_previsit_certificates():
    data = json.loads(guard.OUT.with_name("core_flight.json").read_text())
    names, _, manifest = guard.packet.work_order.chart()
    assert data["manifest"] == manifest
    assert all(names[int(i)] == h for i, h in data["holders"].items())
    n, radius = data["writes"], data["radius"]
    assert n == 1400 and radius == 64
    # The two mark tests and their terminal events are outside the same box.
    assert radius < min(120, 291 - 221, 194, 435 - 221)
    rates = data["trillionths"]
    for sign, earlier, final, via_mark in [
        ("even", 746, 9160, 3401045),
        ("odd", 549, 5979, 3400769),
    ]:
        assert rates[sign]["outside_upper"] <= final
        assert rates[sign]["mean_preoutside_upper"] <= earlier
        p = Q(earlier, 10**12)
        assert Q(2, 1000) + n * (p + Q(1, 10**6)) <= Q(via_mark, 10**9)
        # Older one-sided comparison, square the remaining allowance for 2√p.
        margin = (Q(207277, 10**6) - Q(2, 1000)) / n - Q(92, 10**6)
        assert margin > 0 and 4 * p < margin**2
    assert rates["separated"]["far435_lower"] > 996 * 10**9


def local_sector():
    names, slots, _ = guard.packet.work_order.chart()
    seats = names[218:224]
    trial = Sector(
        list(zip(seats[:-1], seats[1:], strict=True)),
        dict(zip(seats, (0, 0, 1, 5, 2, 0), strict=True)),
        [-3, -3, -2, -5, -4],
    )
    return trial, seats, slots[218:223]


def test_second_price_native_spectral_projection():
    trial, seats, slots = local_sector()
    assert slots.tolist() == [2, 1, 0, 1, 5]
    branch = trial.launch()
    reverse = np.zeros_like(branch)
    partner = list(trial.initial)
    i, j = (trial.owners.index(seats[k]) for k in (2, 4))
    partner[i], partner[j] = partner[j], partner[i]
    reverse[trial.words.index(tuple(partner))] = 1
    both = np.column_stack((branch + reverse, branch - reverse)) / np.sqrt(2)
    after = expm(-1j * trial._generator([2])) @ both
    levels, axes = np.linalg.eigh(trial._generator([1, 3]))
    high = levels - trial.electric[0] > pi
    freq = np.sum(abs(axes[:, high].T @ after) ** 2, axis=0)
    np.testing.assert_allclose(
        freq, np.array(guard.second_price()) * 1e-9, rtol=0, atol=1e-9
    )
    assert freq[0] < 1e-24 and freq[1] > 0.2091
    np.testing.assert_allclose(abs(after[:, 0]), abs(after[:, 1]), rtol=0, atol=1e-13)


def test_b2_second_moment_from_two_link_reports():
    trial, _, _ = local_sector()
    eye, g = np.eye(len(trial.words)), pi / 4
    price = np.square(np.asarray(trial.fluxes)) / 108
    c = price[:, [0, 2, 4]].sum(1) - trial.electric[0]
    squares = np.zeros_like(c)
    choices = []
    for j in (1, 3):
        swap = trial.swaps[j]
        z = (price[:, j] - price[swap, j]) / 2
        c += price[:, j] - z + g
        squares += z**2 + g**2
        choices.append((2 * np.diag(z), -2 * g * eye[swap]))
    estimate = np.diag(c**2 + squares)
    for left in choices[0]:
        for right in choices[1]:
            joint = left @ right
            np.testing.assert_array_equal(joint, right @ left)
            estimate += (c[:, None] * (left + right) + joint) / 2
    h = trial._generator([1, 3]) - trial.electric[0] * eye
    np.testing.assert_allclose(estimate, h @ h, atol=1e-13, rtol=0)

    # In the stay orbit, mix ++ with -- or +- with -+. Identical marginals.
    left_ix, right_ix = trial.swaps[[1, 3]]
    ix = [0, right_ix[0], left_ix[0], left_ix[right_ix[0]]]
    frame = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    basis = np.kron(frame, frame)
    contrast = basis @ np.diag([0.5, -0.5, -0.5, 0.5]) @ basis.T
    assert np.max(abs(np.diag(contrast))) < 1e-14
    for i in (0, 1):
        assert (
            np.max(abs(np.trace(contrast.reshape((2,) * 4), axis1=i, axis2=i + 2)))
            < 1e-14
        )
    assert abs(np.trace(estimate[np.ix_(ix, ix)] @ contrast) - 4 * g**2) < 1e-13


def test_price_sector_enclosure():
    trial, seats, slots = local_sector()
    split = False
    for t in set(slots):
        active = np.flatnonzero(slots == t)
        generator = trial._generator(active)
        blocks = {}
        for i, word in enumerate(trial.words):
            values = [word[trial.owners.index(x)] for x in seats]
            for j in active:
                values[j : j + 2] = sorted(values[j : j + 2])
            blocks.setdefault(tuple(values), []).append(i)
        for idx in blocks.values():
            free = 108 * trial.electric[idx]
            assert np.ptp(free) <= 108
            levels = np.linalg.eigvalsh(108 * generator[np.ix_(idx, idx)])
            assert free.max() - levels.min() <= 108 + 1e-10
            assert levels.max() - free.min() <= 108 + 162 * pi + 1e-10
            split |= np.ptp(free) > 1
            assert all(set(trial.swaps[j, idx]) == set(idx) for j in active)
    assert split


def test_exact_spectator_pullback_on_meeting_columns():
    # A dense one-body score sees interference with separated configurations.
    # Equality includes every row on these columns.
    trial, seats, slots = local_sector()
    rows = np.array([[w[trial.owners.index(i)] for i in seats] for w in trial.words])
    loc = np.array([np.flatnonzero(row) for row in rows])
    colors = np.take_along_axis(rows, loc, axis=1)
    words = (colors[:, None, :] == colors[None, :, :]).all(axis=2)
    vector = np.exp(0.3j * np.arange(6) ** 2) / np.sqrt(6)
    score = np.outer(vector, vector.conj())
    mismatch = 0
    for t in set(slots):
        active = np.flatnonzero(slots == t)
        u = expm(-1j * trial._generator(active))
        for rank in (0, 2):
            p = loc[:, rank]
            same = words & np.all(
                loc[:, None, [1, 2 - rank]] == loc[None, :, [1, 2 - rank]], axis=2
            )
            direct = u.conj().T @ (score[np.ix_(p, p)] * same) @ u
            other = np.zeros_like(direct)
            for b in (5, -27) if rank == 0 else (9, -15):
                gen = np.diag(np.arange(6) * b / 108)
                for j in active:
                    gen[j : j + 2, j : j + 2] += pi / 4 * np.array([[1, -1], [-1, 1]])
                v = expm(-1j * gen)
                sector = np.array([slopes(w)[rank] == b for w in colors])
                other += (v.conj().T @ score @ v)[np.ix_(p, p)] * same * sector
            for j in (0, 1):
                hit = np.isin(loc[:, j], active) & (loc[:, j] + 1 == loc[:, j + 1])
                error = abs((direct - other)[:, hit]).max(initial=0)
                if rank != 2 * j:
                    assert error < 2e-13
                else:
                    mismatch = max(mismatch, error)
    assert mismatch > 0.01
