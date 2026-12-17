"""Unbooked kinematics from a strict opening and independent held-out comparisons."""

from fractions import Fraction
from itertools import combinations
from math import sqrt

import numpy as np
import pytest

from ....reciprocal_seam.electric import swap_term
from . import aligned, born
from .test_motion import same, saved


def test_archived_cut_is_sealed():
    source, trial = born.archive()
    assert source["first_at_0"] == [96, 97, 98, 99, 100]
    assert source["guide"] == [
        1597171498,
        1597171509,
        1597171517,
        1597171519,
        1597171516,
    ]
    _, data = aligned.read()
    ids = np.searchsorted(data["names"], source["guide"])
    for i in range(1, 5):
        # Each suffix has only one outward offer. There cannot be
        # another enrolled path even through an unreported exterior.
        offers = sum(source["rows"][k][7].bit_count() for k in range(i, 5))
        assert offers == 2 * (4 - i) + 1
        assert ids[i - 1] in data["adjacent"][ids[i]]
    sector, words, fields, start, order = born.release(source)
    assert trial["schedule"] == [[1], [0, 2], [3]]
    assert np.all(np.array(sector.exterior) == 0)
    assert np.array_equal(
        fields, np.cumsum(np.array([0, 1, 1, 1, 0, -3])[words], axis=1)[:, :4]
    )
    assert np.abs(fields).max() == 3
    np.testing.assert_allclose(
        sorted(start[start != 0].real.tolist()), [-1 / sqrt(2), 1 / sqrt(2)], atol=1e-14
    )
    assert abs(start.sum()) < 1e-14 and np.count_nonzero(start) == 2
    assert order.tolist() == [1, 2, 0, 3]


def test_every_booked_return_and_pilot_control():
    source, trial = born.archive()
    for row, pair in zip(saved("born")["return_to_BC"], born.SITES, strict=True):
        assert row["sites"] == list(pair)
        for at in (pair, pair[::-1]):
            # Check the path directly against the local two-holder rule.
            word = [1] * 5
            word[at[0]], word[at[1]] = 4, 5
            field = np.cumsum(np.array([0, 1, 1, 1, 0, -3])[word])[:4].tolist()
            for k in row["booked_edges"]:
                gate = swap_term(word[k], word[k + 1], field[k])
                assert gate.amplitude == 1
                word[k], word[k + 1], field[k] = gate.left, gate.right, gate.flux
            if at == pair:
                assert word == [1, 4, 5, 1, 1] and field == [1, 1, -2, -1]
            else:
                assert word == [1, 5, 4, 1, 1] and field == [1, -2, -2, -1]
    born.pilots(source, trial)
    trial["signed_pilots"][0][0] += 1e-4
    with pytest.raises(AssertionError):
        born.pilots(source, trial)


def test_orders_and_odd_meter():
    result = born.run()
    same(result, saved("born"))
    rows = result["writes"]
    for t in range(5):
        same(rows[t]["birth"], rows[t]["watched_sites"])
    at_two = rows[2]
    assert at_two["birth"]["wide"] > 0.2499 and at_two["birth"]["narrow"] > 0.25
    assert at_two["birth"]["odd_given_wide"] > 0.9985
    assert abs(at_two["marked_order"]["odd_given_wide"] - 0.5) < 1e-12
    # Both controls have the same position as the coherent source at release.
    for arm in born.ARMS:
        assert rows[0][arm]["narrow"] == 1
    assert 0.4679 < rows[5]["birth"]["wide"] < 0.4680
    assert 0.1406 < rows[5]["watched_sites"]["wide"] < 0.1407
    assert 0.4288 < rows[5]["marked_order"]["wide"] < 0.4289
    assert (
        rows[5]["birth"]["left_reads_negative"]
        - rows[5]["marked_order"]["left_reads_negative"]
        > 0.05
    )
    assert len(result["histories"]) == 9
    assert len({tuple(r["through_four"][-1]) for r in result["histories"]}) == 9
    for t in range(5):
        # Marginalize the nine reconstructed histories. No intermediate
        # measurement is used in the probabilities on the right.
        p = np.zeros(10)
        for hist in result["histories"]:
            p[born.SITES.index(tuple(hist["through_four"][t]))] += hist["probability"]
        np.testing.assert_allclose(p, rows[t]["birth"]["sites"], atol=2e-13)
    assert result["first_merge_at_five"] == [[0, 2], [0, 3], [0, 2]]


def test_alignment_and_reachable_velocities():
    source, _ = born.archive()
    sector, words, fields, _, _ = born.release(source)
    _, data = aligned.read()
    names, p, _, h, _ = aligned.patch(data)
    ix = np.searchsorted(names, source["guide"])
    axial = (aligned.A + aligned.B) * p[ix] - aligned.B * h[ix]
    assert [pair for pair in born.SITES if axial[pair[0]] == axial[pair[1]]] == [
        (0, 2),
        (1, 3),
    ]
    # Mismatch alternatives on the first comparison are all distinct.
    basis = [i for i, w in enumerate(words) if np.ptp(axial[w >= 4]) == 0]
    peers = sector.swaps[0, basis]
    assert len(set(peers)) == len(basis) == 4 and set(peers).isdisjoint(basis)
    assert (
        max(
            abs(int(fields[i, 1] ** 2 - fields[j, 1] ** 2))
            for i, j in zip(basis, peers, strict=True)
        )
        == 8
    )
    # g=pi/4, t=d^2. omega-g=t/(omega+g). Use .78<g<=omega<.80
    # and sin(2delta)>=2delta-(2delta)^3/6. This rational lower
    # bound decreases with t on [0,1/729].
    t = Fraction(1, 729)
    floor = (1 + Fraction(5, 4) * t - (2 * t / Fraction(3, 2)) ** 3 / 6) / (
        2 * (1 + t / Fraction(78, 100) ** 2)
    )
    assert floor > Fraction(4997, 10000)
    assert min(born.alignment_loss(source)) > float(floor)
    # The site probabilities at the third write, pooled over both
    # orders, give simultaneous support for all three displacements.
    rows = saved("born")
    assert min(rows["writes"][3]["birth"]["sites"][k] for k in (1, 2, 3)) > 0.12


def test_beacon_predictions_and_error_budget():
    source, _ = born.archive()
    result = saved("born")["chart"]
    # Independently use the signed steps of the full Level 202 survey.
    _, data = aligned.read()
    names, p, t, h, _ = aligned.patch(data)
    ix = np.searchsorted(names, source["guide"])
    xy = np.stack([(aligned.A + aligned.B) * p - aligned.B * h, aligned.B * t], axis=1)[
        ix
    ]
    xy -= xy[2]
    all_positions = []
    for pair, row in zip(born.SITES, result["outcomes"], strict=True):
        left, right = xy[list(pair)]
        actual = np.r_[(left + right) / 2, np.linalg.norm(left - right) / 2]
        all_positions.append(actual)
        # Withhold both far receivers from trilateration. A squared
        # pilot range gives the same prediction as the direct voltage chart.
        np.testing.assert_allclose(
            np.sum((np.c_[xy, np.zeros(5)] - actual) ** 2, axis=1),
            row["squared_ranges"],
            atol=1e-12,
        )
    x = np.array(all_positions)
    _a, b = aligned.A, aligned.B
    z = sqrt(1 + 8 * b * b) / 2
    np.testing.assert_allclose(x[2] - x[4], [0, 0, z - 0.5], atol=1e-12)
    np.testing.assert_allclose(result["height_only"], [z - 0.5, 1], atol=1e-12)
    assert result["different_bearing_cost"] == 43
    assert np.isclose(result["volume_determinant"], (z - 0.5) * b * b / 4)
    assert (
        min(np.linalg.norm(x[i] - x[j]) for i, j in combinations(range(10), 2)) > 0.437
    )
    calibrated = np.array(result["receiver_A"])
    assert np.linalg.norm(np.linalg.inv(calibrated[1:3]), 2) < 2.15
    assert (
        max(np.linalg.norm(q[:2] - xy[0]) for q in x) < 2.73 and x[:, 2].min() > 0.425
    )
    eps = 1e-4
    planar = sqrt(2) * 2.15 * eps
    dz2 = eps + 2 * 2.73 * planar + planar**2
    dz = dz2 / (0.425 + sqrt(0.425**2 - dz2))
    error = np.hypot(planar, dz)
    assert error < 0.0022
    three = x[[2, 1, 3]] - x[4]
    assert np.linalg.norm(three) ** 2 < 2.2
    lower = 2 * abs(np.linalg.det(three)) / np.linalg.norm(three) ** 2
    assert lower > 0.13 and 2 * sqrt(3) * error < 0.008
    # A station giving a radius smaller than its horizontal distance
    # must be rejected. No numerical clipping of a failed height test.
    with pytest.raises(ValueError):
        born.locate(calibrated[:3], np.array([0, 0, 0]))


def test_distinguishing_a_direction_sensitive_reader():
    _, data = aligned.read()
    names, p, t, h, _ = aligned.patch(data)
    xy = np.stack([(aligned.A + aligned.B) * p - aligned.B * h, aligned.B * t], axis=1)
    source = [1597171509, 1597171516]
    control = [1597171519, 1597171511]
    i, j = np.searchsorted(names, [source, control])
    assert names[i].tolist() == source and names[j].tolist() == control
    np.testing.assert_allclose(xy[i].mean(axis=0), xy[j].mean(axis=0), atol=1e-13)
    assert (
        abs(np.linalg.norm(xy[i[0]] - xy[i[1]]) - np.linalg.norm(xy[j[0]] - xy[j[1]]))
        < 1e-12
    )

    def power(ids):
        return np.mean(np.sum((xy[:, None, :] - xy[ids]) ** 2, axis=2), axis=1)

    np.testing.assert_allclose(power(i), power(j), rtol=0, atol=1e-10)
    diff = xy[i[1]] - xy[i[0]]
    mirror = xy[j[1]] - xy[j[0]]
    assert np.prod(diff) * np.prod(mirror) < 0
    assert not set(i).intersection(j)
    mirror_record = saved("mirror")
    assert mirror_record["manifest_sha256"] == born.opening.slice.MANIFEST
    chain = np.array(mirror_record["chain"])
    assert chain[4:].tolist() == born.opening.GUIDE
    # Independently obtain A's outgoing reading from the opposite
    # side of that cut. The suffix B through E has no other exit.
    seen = {"BE": {}, "DF": {}}
    for row in mirror_record["readings"]:
        stocks = np.array(row["stocks"])
        assert stocks[4] == 0
        assert sorted(chain[stocks >= 4].tolist()) == sorted(
            source if row["arm"] == "BE" else control
        )
        opposite = sum([0, 1, 1, 1, 0, -3][w] for w in stocks[5:])
        assert opposite == row["B_to_A"] == -row["A_to_B"]
        hist = seen[row["arm"]]
        hist[-opposite] = hist.get(-opposite, 0) + row["weight"]
    assert seen == {"BE": {1: 1.0}, "DF": {0: 0.5, -3: 0.5}}


def test_the_fifth_pair_rules_out_any_euclidean_fit():
    check = saved("born")["fifth_test"]
    assert min(check["probabilities"]) > 0.014
    d = np.array(check["matched_squared"])
    np.testing.assert_allclose(
        d[:4, :4],
        [[0, 1, 0.5, 0.5], [1, 0, 0.5, 0.5], [0.5, 0.5, 0, 1], [0.5, 0.5, 1, 0]],
        atol=1e-12,
    )
    assert abs(d[0, 4] + d[1, 4] - d[2, 4] - d[3, 4] - 1 / sqrt(5)) < 1e-12
    g = (d[0, None, :] + d[:, 0, None] - d) / 2
    assert np.linalg.eigvalsh(g).min() < -0.01
    # At every count the spectra come from exactly the positive support.
    for row in check["gram_spectra"]:
        assert min(row["centre_and_size"]) > -1e-10
        assert np.sum(np.array(row["centre_and_size"]) > 1e-10) == min(3, row["write"])
        if row["write"] == 5:
            assert min(row["individual_matching"]) < -0.14
        else:
            assert min(row["individual_matching"]) > -1e-10
            assert np.sum(np.array(row["individual_matching"]) > 1e-10) == row["write"]
