"""Independent checks from the enrolled lines, signed words and count tapes."""

import json
from collections import defaultdict
from copy import deepcopy
from fractions import Fraction as F
from itertools import pairwise, product

import numpy as np
import pytest

from ...dynamics import swap_term
from . import collision_centres as centres
from . import collision_check as check
from . import collision_counts as counts
from . import collision_forecast as forecast
from . import collision_later as later
from . import collision_paths as links
from . import collision_source as source
from . import collision_space as reader
from . import kinematic_inference as ki
from .registration import HERE, digest


def load(name):
    return json.loads((HERE / (name + ".json")).read_bytes())


def test_routes():
    data = links.read()
    line = data["line"]
    assert len(line) == 931 and data["versions"].count(0) == 1
    assert line[data["versions"].index(0)] == data["receiver_offset"]
    (left, lp), (right, rp) = data["arms"]
    assert lp == [25, 40, 12, 11, 9, 10] and rp == [28, 30, 24, 13, 8, 9]
    for i, j in product((1, 2, 3), repeat=2):
        move = swap_term(i, j, 0)
        assert (move.left, move.right, move.flux, move.amplitude) == (j, i, 0, 1)
    seams = {frozenset(e) for e in pairwise(line)}
    for dest, _, _ in data["receivers"]:
        for a, b in product(left[3:6], right[3:6]):
            first = list(links.exchanges(line, dest, (a, b)))
            assert all(frozenset(e) in seams for e in first)
            # Fire two distinguishable inputs only for this routing test.
            labels = {v: 1 for v in line}
            labels[a], labels[b] = 2, 3
            for i, j in first:
                term = swap_term(labels[i], labels[j])
                labels[i], labels[j] = term.left, term.right
            assert [labels[x] for x in dest] == [2, 1, 1, 3]
    for fault in ("seams", "versions", "degrees"):
        bad = load("collision_paths")
        if fault == "seams":
            bad[fault][400][-1] += 1
        else:
            bad[fault][0] += 5
        with pytest.raises(AssertionError):
            links.inspect(bad)


def expand(word, order):
    # Integer arithmetic in Z[i]. The common denominator is (1+i)^n.
    amplitudes = {word: 1}
    for j in order:
        new = defaultdict(complex)
        for w, z in amplitudes.items():
            v = list(w)
            v[j], v[j + 1] = v[j + 1], v[j]
            new[w] += z
            new[tuple(v)] += 1j * z
        amplitudes = new
    assert sum(
        int(z.real) ** 2 + int(z.imag) ** 2 for z in amplitudes.values()
    ) == 2 ** len(order)
    return amplitudes


def test_alternating_outputs():
    for order, phase in (([0, 2, 1, 0, 2], 1), ([1, 0, 2, 1, 0, 2], 1 + 1j)):
        a = expand((2, 1, 1, 3), order)
        b = expand((2, 1, 1, 2), order)
        for x, y in ((0, 2), (1, 3)):
            same = [1] * 4
            same[x] = same[y] = 2
            assert b[tuple(same)] == 0
            same[x] = 3
            assert a[tuple(same)] == phase
            same[y], same[x] = 3, 2
            assert a[tuple(same)] == -phase
    # The negative control is a chain of three at the specified counts.
    for n in range(1, 9):
        for i in range(3):
            rows = []
            for right in (2, 3):
                w = [2, right]
                w.insert(i, 1)
                values = [0] * 3
                for word, z in expand(tuple(w), ([0, 1] * 4)[:n]).items():
                    values[word.index(1)] += int(z.real) ** 2 + int(z.imag) ** 2
                rows.append(values)
            assert rows[0] == rows[1]


def test_robust_to_unknown_polarizations():
    # The square of the amplitude (S-I)/(1+i)^5 is (I-S)/16.
    # Check the full effect on the two private answers, including
    # the two off-diagonal signs. Also check one missing mark.
    data = links.read()
    for path, ranks, n in data["receivers"]:
        op = source.response(path, ranks, n)
        swap = np.eye(4).reshape(2, 2, 2, 2).swapaxes(0, 1).reshape(4, 4)
        for mask in (5, 10):
            a = op[source.MASKS.index(mask)]
            assert (
                np.max(abs(a[1:, 1:, 1:, 1:].reshape(4, 4) - (np.eye(4) - swap) / 16))
                < 1e-13
            )
            assert np.max(abs(a[0])) < 1e-13 and np.max(abs(a[:, 0])) < 1e-13
        for pair in (path[:2], path[2:][::-1]):
            matrix = source.accepted(pair, 2 * np.pi / 3)
            assert np.max(abs(matrix - np.diag([0.5, 1]))) < 1e-13


def rational_cuts(k):
    # No detector simulation and no fitted positions. The two-arm
    # launch probabilities and interference contrasts are rationals.
    n = (F(1, 2), 0, 0)
    variants = [(F(1, 2), F(1, 2), 0), (F(1, 2), 0, F(1, 2)), (F(4, 5), 0, 0)]
    cases = (
        [(n, n)]
        + [(n, u) for u in variants]
        + [(u, n) for u in variants]
        + [
            ((F(2, 5), F(3, 10), F(-1, 5)), (F(3, 5), F(1, 10), F(-9, 20))),
            ((F(1, 3), 0, F(2, 5)), (F(2, 3), F(-2, 5), 0)),
        ]
    )
    rows = ki.aperture(ki.coefficients(), 0)[k - 3]
    out = []
    for case in cases:
        a = b = x = y = F(0)
        for row, (w, u, v) in zip(rows, case, strict=True):
            c, d, r, s = map(F, row)
            a += c * w
            b += d * (1 - w)
            x += r * u - s * v
            y += s * u + r * v
        out.append([(a + b + x) / 4, (b + x) / 4, y / 4, (a + x) / 4])
    return np.array(out, dtype=object)


def test_exact_counts_and_clock_ceiling():
    raw = load("collision_source")
    table = np.stack((rational_cuts(3), rational_cuts(7)), axis=1).reshape(-1, 4)
    c = table @ np.diag([1, -1, -1, -1]) @ table.T / 16
    # Every ordinary and changed coincidence must match to within
    # rounding of two terminal entries, including crossed times.
    offset = raw["settings"].index("0.3")
    for bank, factor in (
        (raw["trials"][0], 1),
        (raw["trials"][1], 1),
        (raw["filtered"], 4),
    ):
        a = reader.tape(bank["joint"], raw["masks"])[0][offset:, offset:]
        assert max(abs(c * raw["grid"] / factor - a).flat) <= F(11, 10)
    # At exactly two thirds the first cut dominates the second on
    # every direction in every case. At case 6 the second polarity ties.
    gap = table[::2] - F(2, 3) * table[1::2]
    assert min(gap[:, 0]) > 0
    d = gap[:, 0] ** 2 - np.sum(gap[:, 1:] ** 2, axis=1)
    assert list(np.flatnonzero(d == 0)) == [6] and min(d) >= 0
    assert gap[6, 0] == gap[6, 3]
    assert table[12, 0] - table[12, 3] == F(3, 160)
    assert table[13, 0] - table[13, 3] == F(9, 320)
    a = table[::2] - table[1::2]
    d = a[:, 0] ** 2 - np.sum(a[:, 1:] ** 2, axis=1)
    assert list(np.flatnonzero(d < 0)) == [1, 2, 4, 5, 6, 8] and d[0] == 0
    assert np.array_equal(np.repeat(table[:1], 4, axis=0), table[:8:2])


def test_hold_out_all_body_pairs():
    raw = load("collision_source")
    assert raw["apparatus_sha256"] == digest(links.FILE)
    a = raw["trials"][0]
    n = raw["settings"].index("0.3")
    x = reader.tape(a["joint"], raw["masks"])
    model = reader.fit(x, reader.REFERENCES[0], raw["settings"])
    masked = deepcopy(x)
    masked[0][n:, n:] = 0
    masked[1][n:, n:] = 1
    assert np.array_equal(
        reader.fit(masked, reader.REFERENCES[0], raw["settings"]), model
    )
    pts = model[0, n:]
    assert abs(reader.ball(reader.half_space(pts)) - pts).max() < 1e-12
    record = reader.run()
    assert record["max_position_disagreement"] < 4e-9
    assert record["max_velocity_disagreement"] < 5e-10
    assert max(record["collision_errors_from_DF_CG_E"]) < 0.00033
    assert (
        max(
            max(errors.values())
            for team in record["single_arrival_errors"]
            for errors in team
        )
        < 0.00019
    )
    for report in record["teams"]:
        assert report["withheld"] == 324 and report["max_other_team_error"] < 2.5e-10
        for test in report["rank_L_R"]:
            assert test["first"][1] < -0.005 and test["displacement"][1] < -0.002
        assert report["control"]["turned"] - report["control"]["ordinary"] > 0.06
        assert report["control"]["max_two_mark_change"] < 3e-12


def test_changed_observer():
    data = centres.run()
    assert abs(np.array(data["new_centre_in_first"]) - [0, 0, 0.6]).max() < 1e-8
    assert data["lorentz_residual"] < 1e-9 and data["unused_pilot_error"] < 1e-9
    assert data["max_position_error"] < 1e-8 and data["max_velocity_error"] < 2e-9
    assert data["max_cosh_distance_error"] < 6e-8
    assert data["max_conditional_error_no_change"] > 0.027
    assert data["max_conditional_error"] < 1e-9
    assert data["max_change_in_local_squared_range"] > 0.26
    assert all(bounds[1] < 0 for bounds in data["scaled_determinants"])
    assert data["polarities"]["six_worst_gap_at_0.002"] > 0.005
    assert data["polarities"]["max_error"] < 0.00043
    assert (
        abs(data["optical_radial_echo_R_over_c"][0] - 2 * np.arctanh(1 / np.sqrt(2)))
        < 1e-8
    )


def test_later_forecast():
    earlier = forecast.run()
    assert max(earlier["disagreement_before_testing"].values()) < 5e-9
    report = check.run()
    for panel in report["results"]:
        assert panel["ordered_pairs"] == 324
        assert panel["max_alternating_error"] < 6e-11
        assert panel["max_conditional_error"] < 2.5e-8
        assert panel["max_position_error"] < 8e-9
        assert panel["max_velocity_error"] < 2.1e-9
        assert panel["position_without_velocity"]["minimum_worst_error"] > 0.006


def test_finite_contrast():
    from math import log

    for r in (counts.run(), load("collision_counts")):
        assert r["risk_for_rounded_law"] < 3.1e-10
        assert r["forecast_sha256"] == digest(forecast.FILE)
        assert r["later_sha256"] == digest(later.FILE)
        for j, reading in enumerate(r["readings"]):
            tape = dict(zip(r["masks"], reading["all_masks"], strict=True))
            n = sum(tape[k] for k in (3, 5, 6, 9, 10, 12))
            k = tape[5] + tape[10]
            assert sum(tape.values()) == r["trials_per_setting"][j // 2]
            assert k == reading["alternating"] and n == reading["two_marks"]
            lo, hi = reading["conditional_interval"]
            assert lo < reading["conditional_forecast"] < hi
            assert lo < k / n < hi
            for bound in (lo, hi):
                assert (
                    k * log(k / (n * bound))
                    + (n - k) * log((n - k) / (n * (1 - bound)))
                    >= 24
                )
            if j % 2:
                assert r["readings"][j - 1]["conditional_interval"][0] - hi > 0.006


def same(a, b):
    if isinstance(b, dict):
        assert a.keys() == b.keys()
        for k in b:
            same(a[k], b[k])
    elif isinstance(b, (float, int)):
        assert abs(a - b) < 1e-8
    elif isinstance(b, (list, tuple)):
        assert len(a) == len(b)
        for x, y in zip(a, b, strict=True):
            same(x, y)
    else:
        assert a == b


def test_receipts():
    for generator in (reader, centres, forecast, check):
        same(generator.run(), load(generator.__name__.split(".")[-1]))
    for generator in (source, later):
        fresh = generator.run()
        saved = load(generator.__name__.split(".")[-1])
        assert fresh["manifest_sha256"] == saved["manifest_sha256"]
        for section in fresh["trials"] + (
            [fresh["filtered"]] if "filtered" in fresh else []
        ):
            a = next(
                s
                for s in saved["trials"]
                + ([saved["filtered"]] if "filtered" in saved else [])
                if s.get("receivers", s.get("receiver"))
                == section.get("receivers", section.get("receiver"))
                and s.get("writes") == section.get("writes")
            )
            for k in ("joint", "turned_second"):
                if k in a:
                    assert abs(np.array(a[k]) - np.array(section[k])).max() <= 1
                    assert abs(np.array(a[k]).sum(axis=-1) - saved["grid"]).max() <= 6
