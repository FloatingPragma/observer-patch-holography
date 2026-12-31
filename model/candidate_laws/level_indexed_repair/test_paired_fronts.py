"""Verify the frozen level-indexed pulse, motion and interval comparisons."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
import runpy

import pytest

HERE = Path(__file__).resolve().parent / "experiments" / "paired_fronts"
C = runpy.run_path(str(HERE / "coincidence.py"))
A = runpy.run_path(str(HERE / "rate.py"))
S = runpy.run_path(str(HERE / "separation.py"))
P = runpy.run_path(str(HERE / "paths.py"))
T = C["T"]
M = T["M"]
R = M["R"]


@pytest.mark.parametrize("key", R["CASES"])
def test_openings(key):
    result = P["check"](key, key in ("3", "202", "thin"))
    if key == "thin":
        assert result == {"agree": 10683, "different": 11817}
        assert R["check"](key)[0] == {
            "chart": 7, "located": 14, "beacon": 5, "target": 1117, "completed": 2323}
    else:
        assert result == {"agree": 22500}


def test_blind_control():
    control = S["B"]["check"]("thin")
    assert (control["accepted"], control["located"], control["inside"]) == (2, 0, 2)


@pytest.mark.parametrize("key", ("3", "202"))
def test_separation_and_motion(key):
    S["B"]["check"](key)
    _, table = S["B"]["measurement_table"](key)
    assert S["profiles"](table) == {
        "ball": 28, "column": 12, "diagonal": 7, "aligned": 103, "exact": 5253,
        "under": 1710, "false_one": 399}
    counts, paths = M["check"](key)
    assert counts["predicted"] == 210 and counts["absorbed"] == 35
    assert (counts["initial"], counts["continuous", 6]) == (12, 0)
    assert (counts["nonlinear"], counts["simultaneous"], counts["block"], counts["old"]) == (
        (14, 9, 2046, 1780) if key == "3" else (15, 10, 2044, 1740))
    aligned = S["moving"](R["calibrate"](R["load"](key)), paths)
    assert (aligned["aligned", 3], aligned["fixed", 3], aligned["varied"]) == (
        (3, 1, 3) if key == "3" else (4, 0, 2))


@pytest.mark.parametrize("key", ("3", "202"))
def test_clocks(key):
    triples, blocks = T["check"](key)
    assert (triples["wrong"], blocks["wrong"], blocks["corrected"], blocks["held"]) == (
        (404, 4, 80, 665) if key == "3" else (459, 2, 146, 656))
    result = A["check"](key)
    expected = {"3": ((1477, 2, 2051), (2411, 27, 2040)),
                "202": ((1477, 7, 2051), (2411, 14, 2044))}
    for seed, unique, old in expected[key]:
        row = result[seed, True]
        assert row["intended"] == row["unit"] == row["tests"] == 2052
        assert row["triple"] == 684 and row["hit"] == 4104
        assert row["fractional"] == unique
        assert result[seed, False]["unit"] == old


def test_identification():
    for errors in product((0, 1), repeat=3):
        dates = [2*i+e for i, e in enumerate(errors)]
        assert {a for a, _ in A["inverse"]([17+3*t for t in dates])} == {3}
        lo, hi = A["fractional"](dates)
        assert lo <= 1 <= hi
        assert (lo == hi) == (errors[0] == errors[2] != errors[1])
    assert A["fractional"]((2, 4, 6)) == (Fraction(3, 4), Fraction(5, 4))
    assert A["inverse"]((1, 2, 9)) == set()
    assert A["inverse"]((None, 2, 5)) == set()
    assert C["check"]() == {"separated": 9, (1, 3): 4, (1, 2): 2, (1, 1): 1, (0, 1): 2}
    with pytest.raises(AssertionError):
        C["pins"]((1, 2, 2, 3), (3, 4, 7, 7))
    with pytest.raises(AssertionError):
        C["pins"]((1, 1, 2, 3), (3, 3, 7, 7))


def test_changed_payer_word_is_rejected():
    roster = {"0": [[], [1]], "1": [[0], []]}
    assert C["receipts"](0, {0: "1b63", 1: "1860"}, roster) == (1, 1, 2, 2)
    with pytest.raises(AssertionError):
        C["receipts"](0, {0: "1b63", 1: "1060"}, roster)


def test_silent_intervals():
    on_site = runpy.run_path(str(HERE / "reported.py"))
    assert on_site["S"]["check"]() == {
        (1, 1): 48, (2, 2): 36, (2, 1): 12, "twin": 4, "prediction": 24}
    assert on_site["check"]() == {
        ("reading", 3): 36, ("reading", 6): 36, "probes": 24,
        ("control", 0): 24, ("control", 3): 12, ("control", 5): 12}
    predict = on_site["forecast"]
    assert predict([0]*5+[5]) is None
    with pytest.raises(AssertionError):
        predict([0]*5+[3, 6])


def test_no_reply_no_clock():
    read = runpy.run_path(str(HERE / "silence.py"))["return_clock"]
    at_p = [(4, 3, 1, 0), (3, 0, 1, 0), (4, 3, 2, 0), (3, 0, 2, 0)]
    at_side = [(4, 3, 1, 0), (3, 4, 1, 0), (4, 3, 2, 0)]
    assert read(0, 3, 4, at_p, at_side) == 1
    with pytest.raises(AssertionError):
        read(0, 3, 4, at_p, at_side[::2])


def test_joint_calendars():
    clock = runpy.run_path(str(HERE / "calendars.py"))
    answers = clock["check"]()
    expected = {
        ("discovery", "burst"): (2709, 0, 0, 32, 18, 0),
        ("held", "burst"): (2783, 3, 1, 32, 11, 2),
        ("discovery", "metered"): (2709, 0, 0, 32, 0, 0),
        ("held", "metered"): (2783, 0, 0, 32, 2, 0),
    }
    for arm, totals in expected.items():
        assert tuple(answers[arm][k] for k in (
            "tickets", "receipts", "blocks", "busy", "outside", "pinned")) == totals


def test_calendar_order_constraint():
    clock = runpy.run_path(str(HERE / "calendars.py"))
    # Direction 0 forces unit rate and offset one. Direction 1 by
    # itself admits offset two. The middle two direction-0 tickets are
    # forced to the very same date at A despite an intervening reply.
    rows = [(0, 0, 0), (1, 0, 2), (0, 0, 2), (1, 0, 2), (0, 0, 2),
            (1, 4, 6), (0, 4, 6), (0, 7, 7)]
    assert clock["solve"](rows) is None
    assert clock["solve"](rows[:-1]) == (Fraction(5, 7), Fraction(2, 7), Fraction(5, 7))
    with pytest.raises(AssertionError):
        clock["verify"](rows, 1, 1, 1)


def test_hidden_optical_launches():
    catch = runpy.run_path(str(HERE / "catch_clock.py"))
    assert catch["check"]() == (
        {13: 8356, 12: 1966, 7: 8},
        {"reports": 194, "trials": 18, ("control", 1): 8, ("control", 0): 8},
    )


def test_optical_return_and_invalid_reports():
    catch = runpy.run_path(str(HERE / "catch_clock.py"))
    common = catch["routes"]()[1][-5165:]
    station = catch["B"]
    # A grant at B buys the first issue. Only the return adds a receipt.
    assert catch["interrogate"](common, lambda u: int(u == station)) == 4
    with pytest.raises(AssertionError):
        catch["interrogate"](common, lambda u: 0)
    with pytest.raises(AssertionError):
        catch["interrogate"](common, lambda u: 2)
    with pytest.raises(AssertionError):
        catch["verify_report"]([station, catch["D"], 2, "0402", "00"*32],
                               station, {station: 1})


def test_all_nonnegative_side_weights():
    side = runpy.run_path(str(HERE / "off_contact.py"))
    assert side["check"]() == {
        "1507/3/3": ((113, 113, 121, 113), Fraction(113, 109), (113, 111)),
        "1507/5/3": ((95, 95, 95, 95), Fraction(95, 93), (95, 95)),
    }
    # Cancelling the overall origin alone would mix different travel times.
    with pytest.raises(AssertionError):
        side["bound"]({(34, 1): (1, 0, 0, 0), (57, 1): (0, 0, 0, 0)},
                      {(34, 1): 1, (57, 1): -1}, (1, 0, 0, 1))


@pytest.mark.parametrize("key", ("3", "reverse", "thin", "202"))
def test_joint_intervals(key):
    moving = runpy.run_path(str(HERE / "moving.py"))
    stats, counts = moving["check"](key)
    if key == "thin":
        assert stats == {"addresses": 34, "third": 25, "fronts": 988}
        assert counts == {}
        return
    assert stats == {"addresses": 61, "third": 61, "fronts": 3721}
    assert counts == {(4, 4): (269, 111), (8, 2): (146, 0), (8, 0): (19, 19)}
    axis = runpy.run_path(str(HERE / "axis.py"))
    tally, observers = axis["check"](key)
    assert tally == {"arms": 54, "comparisons": 540, "positive": 180}
    assert len({u for pair in observers for u in pair}) == 6


def test_lattice_and_integral():
    m = runpy.run_path(str(HERE / "moving_limit.py"))
    count, volume = m["count"], m["volume"]
    assert [count(4, 4), count(8, 2), count(8, 0)] == [269, 146, 19]
    for scale in (1, 2, 4, 8, 16, 32):
        assert count(8*scale, 0) == sum((1+min(j, 4*scale-j))**2 for j in range(4*scale+1))
    for tip, value in (((4, 4), Fraction(123571, 260)), ((8, 2), Fraction(185441, 360)),
                       ((2, 8), Fraction(23491, 40))):
        s, w = tip
        assert volume(s, w) == value
        assert volume(3*s, 3*w) == 81*value
        # A separate integer sum has a common lattice density of one half.
        n = 32
        ratio = Fraction(2*count(n*s, n*w), n**4)/value
        assert abs(ratio-1) < Fraction(1, 16)


@pytest.mark.parametrize("key,late", (("3", 36), ("202", 77)))
def test_first_route_payments(key, late):
    routes = runpy.run_path(str(HERE / "routes.py"))
    assert routes["check"](key) == {8: 32, 16: 476, "controls": 6, "late": late}
    assert routes["shells"](key) == [(0, 0, 0, 0, 0)]*2
    with pytest.raises(AssertionError):
        routes["unpack"]({1: [2]}, {2: [0]}, 1, [(0, 3)])


def test_routes_on_the_ordinary_front():
    ordinary = runpy.run_path(str(HERE / "ordinary.py"))
    assert ordinary["check"]() == ([6, 18, 42, 90, 186, 378], (41, 755, 754))


def test_opposite_beacon_orders_and_flat_reporting_delay():
    flash = runpy.run_path(str(HERE / "triangle.py"))
    for key, homes, spans in [
        ("3", (1502, 1470, 1854, 2462, 1886, 2526), ((23, 24), (24, 23), (23, 24))),
        ("reverse", (1502, 1470, 1854, 2462, 1886, 2526), ((24, 23), (23, 24), (24, 23))),
        ("202", (570, 748, 1326, 1604, 2414, 2426), ((24, 24), (24, 23), (23, 22))),
    ]:
        assert flash["check"](key) == (homes, spans, (Fraction(299, 49900), 61773))
        # Verify the bound using exact squares, with a different scale
        # and a positive but much tighter margin than in the main witness.
        data = flash["panel"](key)
        dates = flash["arrivals"](data)
        assert flash["construction"](data, dates, scale=Fraction(86602, 100000),
                                     delay=Fraction(72, 1000), radius=200000)[0] > 0
        # Even with no finite-radius penalty, 0.0717 cannot reach the limit.
        assert (7-Fraction(717, 10000))**2 > 48
        assert (7-Fraction(718, 10000))**2 < 48
        with pytest.raises(AssertionError):
            flash["construction"](data, dates, scale=Fraction(866025, 1000000),
                                  delay=Fraction(717, 10000), radius=2000000)
    assert flash["check"]("thin") is None


@pytest.mark.parametrize("key", ("4", "3", "reverse", "202"))
def test_static_clock_forecast_and_date_constraints(key):
    dates = runpy.run_path(str(HERE / "ring_dates.py"))
    ring = dates["R"]
    assert ring["check"](key) == dict(
        calibration=2144, outside=135126, band=9188, implied=197940,
        paths=44494, absences=50308, violations=0, hex_errors=0, enrolled_dates=759, third=61)
    assert dates["audit"](ring["labels"](ring["source"](key))) == (775, 787)
    if key == "4":
        assert ring["check"]("thin") is None
        # The two sums in the bound must have the same endpoints,
        # regardless of how the local clocks vary between readings.
        for mark in range(15):
            assert sum((i+8 == mark)-(i == mark) for i in range(7)) == sum(
                (i+7 == mark)-(i == mark) for i in range(8))
        assert Fraction(101, 100)**2 < Fraction(49, 48) < Fraction(1011, 1000)**2


def test_level_four_forward_paths():
    """Independently carry each individual mark forward through the saved books."""
    ring = runpy.run_path(str(HERE / "ring.py"))
    data = ring["source"]("4")
    points = ring["labels"](data)
    sends, receipts, out = defaultdict(list), defaultdict(list), defaultdict(list)
    marks = {}
    for address, (neighbours, order, words) in data["books"].items():
        u = int(address)
        arrivals = [0]
        for i, byte in enumerate(bytes.fromhex(words), 1):
            slot = byte % 8
            if slot < 3:
                sends[u, neighbours[slot]].append((i, byte >> 3))
            else:
                receipts[order[slot-3], u].append((i, byte >> 3))
                arrivals.append(i)
        if u in points:
            marks[u] = arrivals[::3][:15]
            assert len(marks[u]) == 15
    for (u, v), calls in sends.items():
        for (i, first), (j, second) in zip(calls, receipts[u, v]):
            assert first == second
            out[u].append((i, v, j))
    for calls in out.values():
        calls.sort(reverse=True)

    for u, (x, y) in points.items():
        for mark, start in enumerate(marks[u]):
            pending = [u]
            seen = {u: start}
            for a in pending:
                for i, b, j in out[a]:
                    if i <= seen[a]:
                        break
                    if j < seen.get(b, 121):
                        seen[b] = j
                        pending.append(b)
            for v, (r, s) in points.items():
                delay = (abs(x-r)+abs(y-s)+abs(x+y-r-s))//2
                for n in range(mark, 15):
                    assert (seen.get(v, 121) <= marks[v][n]) == (n-mark >= delay)


def test_comoving_premises_and_positive_curvature_bound():
    optical = runpy.run_path(str(HERE / "optical.py"))
    for key, centre, corners in [
        ("4", 612, (52, 4, 1548, 1620, 900, 972)),
        ("3", 2302, (1502, 1470, 2462, 2526, 1886, 1854)),
        ("reverse", 2302, (1502, 1470, 2462, 2526, 1886, 1854)),
        ("202", 1338, (570, 748, 1604, 2426, 2414, 1326)),
    ]:
        assert optical["check"](key) == (centre, corners, {4: 264, 7: 96})
    assert optical["check"]("thin") is None
    # Even the weaker twice-iterated adjacent ratio suffices at q=1.
    b = Fraction(7, 8)
    t = (b/(2-b))**2
    assert b*b*(1+t)**2 > 1+t+t*t
    # Check the sharper bound, including the displayed decimal, exactly.
    for q in (1, Fraction(10011, 10000)):
        ell = (b/q)**2
        assert ell**2-6*ell+4 < 0
    assert b**4-6*b*b+4 == Fraction(-31, 4096)


def test_equal_first_span_and_different_second_spans():
    from math import log
    # Numerically integrate the three proposed comoving clocks, independently
    # of the closed-form integral. All three are strictly positive.
    def span(a, begin, n=4096):
        return 7*sum(a(begin+7*(i+0.5)/n) for i in range(n))/n
    for scale, second in [(lambda t: 1, 7), (lambda t: log(2)*2**(t/7), 14),
                          (lambda t: log(3)*3**(t/7)/2, 21)]:
        assert abs(span(scale, 0)-7) < 1e-7
        assert abs(span(scale, 7)-second) < 1e-7


def test_all_expansion_count_bounds():
    counter = runpy.run_path(str(HERE / "optical_counts.py"))
    totals = []
    for key in ("4", "3", "reverse", "202"):
        result = counter["check"](key)
        assert len(result) == 6
        totals.extend(counter["bounds"](rows) for rows in result.values())
        if key == "4":
            assert result[52] == ((1053, 1045, 1038, 990, 1066, 1103),
                                  *((156, 156, 159, 142, 163, 173),)*3)
            assert counter["bounds"](result[52]) == (3159, 478, Fraction(495, 71),
                                                     Fraction(1621, 7939))
    assert max(r[2] for r in totals) == Fraction(1026, 127) < 10
    assert min(r[3] for r in totals) > Fraction(14, 100)
    assert counter["check"]("thin") is None
    assert Fraction(3159, 478) < (1+Fraction(877, 1000))**3
    assert Fraction(3159, 4780) < 1-Fraction(36, 5)/Fraction(461, 100)**2


def test_overlapping_diamond_weights():
    def height(t, a, b):
        return max(0, min(t-a, b-t))
    # All four functions are affine between successive knots. Check the
    # decomposition there and on a finer grid with a varying density.
    volumes = [0]*4
    for i in range(12*17+1):
        t = Fraction(i, 17)
        h = [height(t, a, b) for a, b in ((0, 12), (0, 6), (3, 9), (6, 12))]
        assert h[0] == h[1]+2*h[2]+h[3]
        for j, r in enumerate(h):
            volumes[j] += (1+(i % 7)**4)*r**3
    assert volumes[0] >= volumes[1]+8*volumes[2]+volumes[3]


def test_round_sphere_at_both_diameter_ranges():
    census = runpy.run_path(str(HERE / "optical_counts.py"))
    errors = census["round_errors"]
    table = census["check"]("4", census["ROUND"])
    assert set(table) == {52, 4, 1548, 1620, 900, 972}
    for u, vectors in table.items():
        counts = tuple(sum(v[3:]) for v in vectors)
        assert min(errors(counts)) > 0
        if u == 52:
            assert counts == (168, 35, 35, 35, 3959, 1897, 1897, 718)
            assert errors(counts) == (Fraction(883, 8471), Fraction(1, 9))
            assert min(errors(counts)) > Fraction(104, 1000)
            assert all(min(errors(slot)) > 0 for slot in zip(*vectors, strict=True))


def test_receiver_52_count_from_two_independent_cuts():
    # Build lower and upper book positions by passing thresholds along
    # complete matched payments. No masks or recursive ancestry calls.
    from bisect import bisect_left, bisect_right
    data = runpy.run_path(str(HERE / "ring.py"))["source"]("4")
    sends, receives = defaultdict(list), defaultdict(list)
    arrivals = defaultdict(list)
    for address, (near, order, words) in data["books"].items():
        u = int(address)
        for k, byte in enumerate(bytes.fromhex(words), 1):
            slot = byte % 8
            if slot < 3:
                sends[u, near[slot]].append(k)
            else:
                receives[order[slot-3], u].append(k)
                arrivals[u].append(k)
    out, back = defaultdict(list), defaultdict(list)
    for (u, v), calls in sends.items():
        for i, j in zip(calls, receives[u, v]):
            out[u].append((i, v, j))
            back[v].append((-j, u, -i))

    def thresholds(edges, pos):
        todo = [52]
        start = {52: pos}
        for u in todo:
            for i, v, j in edges[u]:
                if i >= start[u] and j < start.get(v, 121):
                    start[v] = j
                    todo.append(v)
        return start

    for a, b, count in [
        (1, 13, 3159), (1, 7, 478), (4, 10, 478), (7, 13, 478),
        (1, 5, 168), (1, 3, 35), (2, 4, 35), (3, 5, 35),
        (1, 14, 3959), (1, 11, 1897), (4, 14, 1897), (4, 11, 718),
    ]:
        lo = thresholds(out, arrivals[52][3*a-1])
        hi = thresholds(back, -arrivals[52][3*b-1])
        total = sum(bisect_right(arrivals[u], -hi[u])-bisect_left(arrivals[u], lo[u])
                    for u in lo.keys() & hi.keys() if lo[u] <= -hi[u])
        assert total-2 == count
