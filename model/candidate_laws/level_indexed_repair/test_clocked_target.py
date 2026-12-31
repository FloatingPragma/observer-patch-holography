"""Audit who paid for the clocked return and the two independent measurements."""

from copy import deepcopy
from hashlib import sha256
import gzip
from pathlib import Path
from runpy import run_path
import subprocess
import sys

import pytest


HERE = (Path(__file__).parent / "experiments/particle_identification/energy"
        / "recoil/shared_motion_reading/hold")


def test_pulse_calibration_on_the_same_purchase():
    """Follow individual doors and rederive the return spacings independently."""
    root = HERE.parents[3] / "duration/free_turns"
    lab = run_path(str(root / "peer_pulse_read.py"))
    lab["check"]()
    chart, *_ = lab["Z"]["inputs"]()
    cases = lab["P"]["new_cases"](chart, "common", lab["COMMON"])
    equations, returns = [], {}

    def walk(panel, arm):
        start = (176, 221, 1)
        here, path = start, {}
        while here != (16, 7, 1):
            # The first joint intake has three exits. At the second
            # follow the payment back to 7, ignoring the other exit.
            [(here, label)] = [(b, k) for a, b, k, _ in panel if a == here
                               and (a != start or b == (221, arm, 2))
                               and (a[1] != 16 or b == (16, 7, 1))]
            assert label not in path
            path[label] = here
        return path

    for key, row in cases.items():
        j, s, i, d = map(int, key.split("/"))
        if i != d:
            continue
        panel = lab["K"]["edges"](chart, row)
        left, right = walk(panel, 176), walk(panel, 178)
        x, y = (list(left.values()).index(lab[k]) for k in ("X", "Y"))
        inner = dict.fromkeys(list(left)[x+1:y+1], 1)
        n = j+s+i+1
        assert len(inner) == 2*n and returns.setdefault(n, inner) == inner
        assert len(left) == len(right) == 14 + 2*n
        assert (lab["THIRD"] in right.values()) == bool(d)
        # One exact row per meeting. No cancellation between releases
        # until both paths have been traced from the observer books.
        equations.append(lab["diff"](dict.fromkeys(left, 1), dict.fromkeys(right, 1)))

    assert len(equations) == 88
    cal = lab["L"]["A"]["Calibration"](select=lambda _: equations)
    g = lab["diff"](returns[2], returns[1])
    assert not cal.implies(g)
    for n in range(2, 14):
        assert cal.implies(lab["diff"](lab["diff"](returns[n], returns[n-1]), g))
    # Exchange two genuine joint records. The same opening at 16
    # cannot certify the choice at 178 or the duration at 52.
    for bad in ("0/0/1/1", "1/0/0/0"):
        with pytest.raises(AssertionError):
            lab["independent"](chart, cases | {"0/0/0/0": cases[bad]})


def test_extreme_pulse_gaps_keep_the_same_transfer_delay():
    """Evaluate two extreme gap ratios directly in a four-grant meeting."""
    lab = run_path(str(HERE.parents[3] / "duration/free_turns/peer_pulse_read.py"))
    chart, *_ = lab["Z"]["inputs"]()
    cases = lab["P"]["new_cases"](chart, "common", lab["COMMON"])
    factor = 10**6
    for index, n in (("0/0/1/1", 2), ("8/3/1/1", 13)):
        row = cases[index]
        panel = lab["K"]["edges"](chart, row)
        rank = lab["P"]["ranks"](chart, row["books"], panel)
        lengthen, compress = lab["pulse_slopes"](rank, 4, True)
        words = list(lab["K"]["entries"](chart, row["books"]))
        # Assign offsets within ties separately on each purchase.
        offset = dict.fromkeys(rank, 0)
        for _ in range(len(rank)):
            changed = False
            for word in words:
                for (a, _), (b, _) in zip(word, word[1:]):
                    if rank[a] == rank[b] and offset[b] <= offset[a]:
                        offset[b] = offset[a] + 1
                        changed = True
            if not changed:
                break
        assert max(offset.values()) < 500
        for direction, p, q in ((lengthen, factor, 1), (compress, 1, factor)):
            scale = (factor-1)*(2000 if p > 1 else 1000)
            date = {a: 1000*k + offset[a] + scale*direction[a] for a, k in rank.items()}
            for word in words:
                stamps = [date[e]-500*issue for e, issue in word]
                assert all(a < b for a, b in zip(stamps, stamps[1:]))
            # Measure both gaps directly on the receipts, including handling.
            work = date[lab["Y"]] - date[lab["X"]]
            gap = date[lab["THIRD"]] - date[lab["SECOND"]]
            assert gap*q*n == work*p


def test_untriggered_clock_and_drift():
    """Trace both payments forward. Check the cancellation on the raw paths."""
    from collections import Counter

    root = HERE.parents[3] / "duration/free_turns"
    lab = run_path(str(root / "peer_cross_read.py"))
    lab["check"]()
    chart, *_ = lab["Z"]["inputs"]()
    rows = lab["P"]["new_cases"](chart, "paired", lab["PAIRED"])
    mem = lab["P"]["new_cases"](chart, "memory", lab["V"]["FIRST"])
    times = lab["V"]["calibrate"](chart, mem)
    remainder = Counter()
    for name in ("AA", "AB", "BA", "BB", "AA2", "AA7"):
        edges = lab["edges"](chart, rows[name])
        dest = (9, 20, 1) if name[1] == "A" else (3, 8, 1)
        for door in (102, 106):
            mark = (102, 139, 1)
            path = []
            while mark != dest:
                [(mark, term)] = [(b, k) for a, b, k, _ in edges if a == mark
                                  and (path or b[1] == door)
                                  and (mark[1] != dest[0] or b == dest)]
                assert term not in path
                path.append(term)
            positive = (door == 102) == (name in ("AA", "AB", "BA"))
            if positive:
                remainder.update(path)
            else:
                remainder.subtract(path)
    remainder.update(times[2])
    remainder.update(times[7])
    remainder.subtract({k: 3*v for k, v in times[1].items()})
    assert not -remainder
    # The twelve surviving terms start at Y and return to X across trials.
    loop = [79, 52, 35, 18, 7, 16, 29, 14, 5, 0, 7, 16, 33, 52]
    assert Counter((k[0], k[1], k[3]) for k in remainder.elements()) == Counter(
        zip(loop, loop[1:], loop[2:]))
    with pytest.raises(AssertionError):
        lab["crossing"](chart, rows | {"AA": rows["early"]}, times)
    with pytest.raises(AssertionError):
        lab["crossing"](chart, rows | {"AA7": rows["AA2"]}, times)
    # A missing passage in the proposed upper witness breaks the equations.
    wrong = lab["COST"] | {(79, 52): 6}
    with pytest.raises(AssertionError):
        lab["slopes"](chart, rows["AA"], lab["edges"](chart, rows["AA"]), wrong)


def test_include_the_paid_setup_in_the_timing_comparison():
    root = HERE.parents[3] / "duration/free_turns"
    lab = run_path(str(root / "peer_memory.py"))
    lab["check"]()
    chart, *_ = lab["Z"]["inputs"]()
    rows = lab["P"]["new_cases"](chart, "memory", lab["FIRST"])
    corrected = lab["P"]["new_cases"](chart, "unturned", lab["FIX"])
    # Substituting the old attempt still passes the order test, but its
    # purchase history cannot calibrate the shorter interval.
    corrected["long/ordered"] = rows["long/ordered"]
    corrected["long/first"] = rows["long/first"]
    with pytest.raises(AssertionError):
        lab["compare"](chart, rows, corrected)

    old = lab["P"]["new_cases"](chart, "carrier", lab["L"]["PINS"]["carrier"])["work"]
    now = rows["work"]
    assert now["books"] == old["books"]
    terms = lab["W"]["read"](chart, old["books"])[3]
    changed = [key for key in terms if lab["keep"](old, key) != lab["keep"](now, key)]
    assert sorted((k[1], k[3]) for k in changed) == [(108, 145), (145, 108)]


def test_bounds_on_a_timed_purchase():
    """Cancel the path equations directly, without solving for the passage delays."""
    from collections import Counter

    root = HERE.parents[3] / "duration/free_turns"
    lab = run_path(str(root / "peer_scale_read.py"))
    lab["check"]()
    run_path(str(root / "peer_limits.py"))["check"]()
    chart, *_ = lab["Z"]["inputs"]()

    def archive(key):
        return lab["P"]["new_cases"](chart, key, lab["PINS"][key])

    scale = archive("scale")
    returns = {}

    def equation(j, s):
        n = 1+j+s
        row = scale[f"{n}/{j}/{s}"]
        (t, tail, right, x, r), _ = lab["paths"](chart, row, lab["START"])
        assert returns.setdefault(n, t) == t
        total = Counter(x)
        total.update(t)
        total.update(tail)
        total.subtract(r)
        total.subtract(right)
        return total

    unit = equation(0, 1)
    unit.subtract(equation(0, 0))

    def rise(m):
        total = Counter()
        for j in range(m):
            total.update(equation(j, 1))
            total.subtract(equation(j, 0))
            total.subtract(unit)
        return total

    proof = equation(8, 4)
    proof.subtract(equation(0, 4))
    proof.subtract(equation(8, 0))
    proof.update(equation(0, 0))
    proof.update(rise(4))
    proof.update(rise(8))
    proof.subtract(returns[13])
    proof.update(returns[1])
    for _ in range(12):
        proof.update(returns[2])
        proof.subtract(returns[1])
    assert not any(proof.values())

    # Identical local journals do not prove that the controller waited.
    ordered = archive("limit")
    assert ordered["long/ordered"]["books"] == ordered["long/both"]["books"]
    ordered["long/ordered"]["prefix"] = {}
    with pytest.raises(AssertionError):
        lab["bracket"](chart, ordered, archive("first_mark"))
    # Neither a missed intake nor an old two-listener label earns a reading.
    with pytest.raises(AssertionError):
        lab["paths"](chart, scale["13/8/3"], lab["START"])
    cut = archive("mix")["cut/13"]["books"]
    full = archive("carrier")["work"]["books"]
    assert {u: cut[u] for u in ("79", "110")} == {u: full[u] for u in ("79", "110")}
    assert lab["reports"](chart, cut)[83] == (110,)
    assert lab["reports"](chart, full)[83] == (110, 114, 56)


def test_time_and_work_on_one_free_purchase():
    """Reconstruct single-flight prefixes without the timing graph."""
    root = HERE.parents[3] / "duration/free_turns"
    lab = run_path(str(root / "peer_weight_read.py"))
    durations = lab["check"]()
    data = lab["S"]["load"]("peer_weight.json.gz", lab["WEIGHT"])
    chart = {int(h): pair for h, pair in data["chart"].items()}
    for key, row in data["cases"].items():
        books = row["books"]
        # Follow each issue to its own signed receipt. Stop on the next visit to 12.
        seen = {int(u): bytearray() for u in books}
        tapes = {int(u): iter(bytes.fromhex(t)) for u, t in books.items()}
        u = 27
        marks = []
        while True:
            op = next(tapes[u])
            assert op < 3
            seen[u].append(op)
            v = chart[u][0][op]
            receipt = next(tapes[v])
            assert receipt == 3 + chart[v][1].index(u)
            marks.append((u, v, bytes(seen[v])))
            seen[v].append(receipt)
            if (u, v) == (5, 12):
                break
            u = v
        path = durations[key]
        endpoints = {((k[0], k[1], k[-2]), (k[1], k[3], k[-1])) for k in path}
        assert endpoints == set(zip(marks, marks[1:]))
        assert len(path) == len(marks) - 1
        assert lab["boundary"](path) == {marks[0]: -1, marks[-1]: 1}

    # Swapping two same-count flights preserves every entry at 12.
    reference = data["cases"]["9"]["books"]
    control = data["cases"]["control"]["books"]
    assert reference["12"] == control["12"]
    assert lab["read"](chart, control)[0] == "control"
    assert lab["read"](chart, reference)[0] == "9"
    assert durations["9"] != durations["control"]
    assert not lab["boundary"](lab["diff"](durations["9"], durations["control"]))

    # Removing a job from an invoice must fail even with the whole route intact.
    damaged = deepcopy(data["cases"]["control"])
    damaged["cuts"]["52/2"]["arms"]["parked"]["price"]["bids"][0].clear()
    with pytest.raises(AssertionError):
        lab["prices"](chart, damaged, lab["read"](chart, control)[1])


def test_two_funded_return_readers():
    root = HERE.parents[3] / "duration/free_turns"
    lab = run_path(str(root / "peer_separate.py"))
    lab["check"]()
    # Read the two announcements with no launch records or other local books.
    chart, *_ = lab["Z"]["inputs"]()
    assert lab["left"](chart, {"79": "0302"}) == 7
    assert lab["left"](chart, {"79": "03010502", "110": "030005010402"}) == 10
    assert lab["right"](chart, {"102": "030205000401"}) == 9
    with pytest.raises(ValueError):
        lab["right"](chart, {"102": "0302050004"})
    with pytest.raises(KeyError):
        lab["left"](chart, {"79": "03010502"})


def test_history_steps_and_separate_ordering_control():
    """Cancel the signed terms explicitly with ten circuits, without elimination."""
    from collections import Counter

    root = HERE.parents[3] / "duration/free_turns"
    lab = run_path(str(root / "peer_steps.py"))
    lab["check"]()
    chart, area, _, _, records, _ = lab["Z"]["inputs"]()
    area = area - {3}
    step, hold = (lab["P"]["new_cases"](chart, name, lab["PINS"][name])
                  for name in ("step", "hold"))

    def read(row):
        return lab["histories"](chart, row["books"], area)

    training = records["67"] | step

    def circuit(pair):
        panel = read(training[pair + "/late"])
        row = max(lab["A"]["T"]["circuits"](panel), key=len)
        assert [v for k, v in row.items() if k[:2] == (16, 33) and k[3] == 52] == [-1]
        return row

    readings = [lab["Z"]["elapsed"](read(records["gate"][f"{i}/{i}/early"])) for i in range(5, 10)]
    for j, weights in enumerate((
        {"7/7": 1, "10/7": -1, "10/6": 1, "6/6": -2, "9/6": 1, "9/5": -1, "5/5": 1},
        {"7/4": -1, "9/6": 1, "9/5": -1, "8/4": 1, "6/6": -1, "5/5": 1},
        {"9/6": 1, "8/5": -1, "6/6": -1, "5/5": 1},
    ), start=1):
        residual = Counter(readings[j+1])
        residual.subtract(readings[j])
        residual.subtract(readings[1])
        residual.update(readings[0])
        for pair, weight in weights.items():
            residual.update({key: weight*n for key, n in circuit(pair).items()})
        assert not any(residual.values())

    # Matching release books alone cannot authenticate a conditional purchase.
    paid = deepcopy(hold["9/7/permit"])
    del paid["permit"]["29"]
    with pytest.raises((AssertionError, KeyError)):
        lab["paid_order"](chart, paid, True, True)
    with pytest.raises(AssertionError):
        lab["paid_order"](chart, hold["9/7/control"], True, True)


def test_three_listeners_and_an_unlicensed_duration():
    root = HERE.parents[3] / "duration/free_turns"
    lab = run_path(str(root / "peer_clock.py"))
    lab["check"]()

    # Two hops with no supporting calibration equations cannot earn one unit.
    read = lab["timer"](lab["A"]["Calibration"](), {("other",): 2})
    a, b, c = (16, 7, 2), (7, 16, 2), (16, 7, 3)
    path = [(a, b, (1,), (16,)), (b, c, (2,), (7,))]
    assert read(path[:1]) is None
    with pytest.raises(AssertionError):
        read(path)

    # A two-query tree can choose its second listener from the first answer.
    rows = {k: {"books": dict(zip("abc", k, strict=True))}
            for k in ("000", "010", "100", "101")}
    answers = {"000": 5, "010": 6, "100": 7, "101": 8}
    assert not lab["two_queries_fail"](rows, answers)


def test_turn_inside_two_calibrated_marks():
    root = HERE.parents[3] / "duration/free_turns"
    lab = run_path(str(root / "peer_span_read.py"))
    lab["check"]()
    chart, _, _, data, _ = lab["inputs"]()
    cases = data["race"]["cases"]
    # One local book distinguishes the reversal but cannot separate 5 from 6.
    for n, same in ((5, {5, 6}), (6, {5, 6}), (7, {7}), (8, {8})):
        detector = {"16": cases[f"{n}/early"]["books"]["16"]}
        for forecast in range(5, 9):
            if forecast in same:
                lab["race_word"](chart, detector, forecast)
            else:
                with pytest.raises(AssertionError):
                    lab["race_word"](chart, detector, forecast)
    # The same first two marks at 12 and first turn at 16 need the other
    # journals to decide which issues lie strictly between the marks.
    early, late = (cases[f"7/{s}"]["books"] for s in ("early", "late"))
    assert early["12"] == late["12"] and early["16"][:18] == late["16"][:18]
    assert lab["bracket"](early, chart) and not lab["bracket"](late, chart)
    with pytest.raises(AssertionError):
        lab["bracket"]({h: early[h] for h in ("12", "16")}, chart)


def test_first_response_and_two_changes():
    root = HERE.parents[3] / "duration/free_turns"
    lab = run_path(str(root / "peer_response.py"))
    lab["check"]()
    # Only one incoming followed by one outgoing qualifies at opening.
    chart, _, training, data, _ = lab["S"]["inputs"]()
    lab["calibration_books"](chart, training)
    single = {"31": "0401"}
    first = list(lab["initial_singles"](chart, single, {31, 46}))
    assert len(first) == 1 and first[0][:2] == ((46, 31, 1), (31, 46, 1))
    for word in ("03040102", "000401", "040102"):
        assert not list(lab["initial_singles"](chart, {"31": word}, {14, 31, 46, 50}))

    books = data["change"]["cases"]["1/1/late"]["books"]
    # A book outside both panels must be irrelevant, but losing a needed
    # book on either path must stop the comparison.
    read = lab["split_readings"]
    assert read(chart, dict(books, **{"29": "ff"})) == read(chart, books)
    for station in ("44", "52"):
        with pytest.raises(AssertionError):
            read(chart, {u: word for u, word in books.items() if u != station})


def test_x_flight_clock_on_the_optical_deposit():
    root = HERE.parents[2] / "rest_pair/optical_x/mobile_meter/flight_clock"
    lab = run_path(str(root / "timing.py"))
    guide = lab["LAB"]
    guide["check"]()
    lab["check"]()
    row = guide["load"]()["6/1"]
    turn = row["trials"]["4"]
    chart = {int(u): pair for u, pair in row["chart"].items()}
    assert guide["motion"](chart, 4, turn) == 3
    # Change an incoming mark without changing the paired payment.
    damaged = deepcopy(turn)
    for k in ("fresh", "real"):
        damaged[k]["books"][str(lab["U"])] = "0b"
    with pytest.raises(AssertionError):
        guide["motion"](chart, 4, damaged)
    # A missing guide deposit cannot pay for E's extra job.
    damaged = deepcopy(turn)
    damaged["vacant"]["price"].pop(0)
    with pytest.raises(AssertionError):
        guide["motion"](chart, 4, damaged)


def test_x_signed_response_after_paid_guide_turns():
    root = HERE.parents[2] / "rest_pair/optical_x/mobile_meter/flight_clock"
    run_path(str(root / "switch_read.py"))["check"]()


def test_x_comparing_unmarked_books_with_one_bit():
    root = HERE.parents[2] / "rest_pair/optical_x/mobile_meter/flight_clock"
    lab = run_path(str(root / "joint_read.py"))
    lab["check"]()
    # Hide every later payment and swap just the count bit between
    # the two cases with identical release books at T.
    runs = lab["load"]()["1"]["panels"]["1/1"]["trials"]
    for flip in (0, 1):
        a, b = [lab["L"]["decode"](runs[f"33/{i}/plain/{flip}"]) for i in (0, 1)]
        t = a[lab["T"]]
        assert t == b[lab["T"]]
        for j, books in enumerate((a, b)):
            u = books[lab["U"]]
            assert lab["compare"](t[:t.index(2)+1], u[:u.index(5)+1], flip) == 2+j


def test_x_rate_and_the_return_that_hides_a_guide():
    root = HERE.parents[2] / "rest_pair/optical_x/mobile_meter/flight_clock"
    study = run_path(str(root / "rate_context.py"))
    lab = study["R"]
    lab["check"]()
    study["check"]()
    t, u = map(str, (lab["T"], lab["U"]))
    for name in ("compensate", "divert"):
        panels = lab["load"](name)["1"]["panels"]
        for flip in range(2):
            key = f"{3 if name == 'compensate' else 4}/25/2/"
            live = panels["1/1"]["trials"][key+f"plain/{flip}"]
            blank = panels["0/0"]["trials"][key+f"vacant/{flip}"]
            # In both configurations U reports the same prefix at its
            # first reply. In only one does T lose the whole distinction.
            def first(books):
                word = bytes.fromhex(books[u])
                return word[:word.index(5)+1]

            assert first(live) == first(blank)
            assert (live[t] == blank[t]) == (name == "compensate")

    # The graph comparison must work with both detector words removed.
    base = lab["load"]("rate")
    chart, homes, cal, unit = lab["train"](base["training"])
    hidden = {k: v for k, v in live.items() if k not in (u, t)}
    graph = lab["view"](chart, homes, hidden, set())
    assert lab["check_gap"](graph, cal, unit, lab["U"], 10) == "+"
    del hidden[str(lab["D"])]
    graph = lab["view"](chart, homes, hidden, set())
    assert lab["check_gap"](graph, cal, unit, lab["U"], 10) == "."


def test_x_two_separately_funded_clocks():
    root = HERE.parents[2] / "rest_pair/optical_x/mobile_meter/flight_clock"
    study = run_path(str(root / "dual_memory.py"))
    lab = study["B"]
    lab["check"]()
    study["check"]()
    chart, _, _, _, cal, unit, _, _ = lab["train"]()
    run = lab["load"]("exit")["10/1"]["trials"]["0/0"]["books"]
    raw = run["26/23/0/plain/0/0"]["books"]
    for p, u, mark in lab["PAIRS"]:
        pair = {k: raw[k] for k in (str(p), str(u))}
        assert lab["contact"](chart, pair, p, u, mark, cal, unit) == "+"
        for hidden in pair:
            with pytest.raises(KeyError):
                lab["contact"](chart, {k: v for k, v in pair.items() if k != hidden},
                               p, u, mark, cal, unit)

    # Reversing the registration order must change I's word even when
    # neither isolated comparison needs that book.
    other = run["26/23/0/plain/0/1"]["books"]
    assert raw.keys() == other.keys()
    assert {k for k in raw if raw[k] != other[k]} == {str(lab["I"])}
    assert {lab["D"], lab["H"]}.isdisjoint({lab["L"], lab["W"], lab["V"]})


def test_x_constant_periods_against_all_signed_orders():
    root = HERE.parents[2] / "rest_pair/optical_x/mobile_meter/flight_clock"
    study = run_path(str(root / "dual_order.py"))
    study["check"]()
    # Both boundary ratios are excluded. Equal arrivals on a strict
    # issue-receipt path would violate a recorded order.
    interval = study["bounds"](((1, 3), (11, 13)), ((4, 2), (13, 10)))
    assert not study["inside"](interval, interval[0])
    assert not study["inside"](interval, interval[1])
    assert study["inside"](interval, 1)


def test_far_clock_on_x_with_two_replies():
    root = HERE.parents[2] / "rest_pair/optical_x/mobile_meter/flight_clock"
    lab = run_path(str(root / "far_read.py"))
    lab["check"]()

    # Withhold the later book and any record of T's intake. The first
    # U prefix alone cannot distinguish the longest route from vacancy.
    entry = lab["load"]("second")["1"]["panels"]["1/1"]
    runs = entry["trials"]["2"]
    key = str(lab["U"])
    for mode, value in (("vacant", -1), ("marked", 5)):
        shot = runs[mode]
        word, pages = shot["reply"][key]
        first = bytes.fromhex(word)
        assert lab["report"](first, pages) is None
        second = [q for q in bytes.fromhex(shot["books"][key]) if q % 8 == 5][1]
        assert lab["report"](first, pages, second) == value

    # A forged page credit leaves the masks, counts and classifier intact.
    # It must still fail the independent bilateral reconstruction.
    panel = lab["load"]("second")["1"]["panels"]["0/0"]
    altered = deepcopy(panel["trials"]["0"]["marked"])
    altered["reply"][key][1][0][1] += 1
    with pytest.raises(AssertionError):
        lab["audit"](panel["setup"]["opening"], 0, "marked",
                     altered["books"], budget=30, shot=altered)


def test_x_timing_without_receiver_or_later_payments():
    root = HERE.parents[2] / "rest_pair/optical_x/mobile_meter/flight_clock"
    lab = run_path(str(root / "timing.py"))
    chart = {int(u): pair for u, pair in lab["W"]["archive"]()["chart"].items()}
    t, y = str(lab["T"]), str(lab["Y"])
    pages = lab["load"]()["1"]["63"]["plain"]
    upstream = {k: v for k, v in pages.items()
                if int(k) not in (lab["T"], lab["U"], lab["LAB"]["E"])}
    paths, early = lab["prefixes"](upstream, chart)
    assert len(early[y]) < len(upstream[y])
    assert lab["prefixes"](early, chart) == (paths, early)
    with pytest.raises(AssertionError):
        lab["prefixes"](early | {t: ""}, chart)
    with pytest.raises(AssertionError):
        lab["prefixes"](early | {y: early[y][:-2]}, chart)
    # Two distinct consecutive receipts from one payer cannot share a slot.
    layout = {0: ([1], [1]), 1: ([0], [0])}
    windows = lab["ranks"](layout, {"0": "0000", "1": "0303"}, [])
    assert windows[0, 1, 2] >= windows[0, 1, 1]+2


def test_readings():
    read = run_path(str(HERE / "read.py"))
    rows = read["check"]()
    assert sum(rows.values()) == 48
    assert rows["outer", 3, "together", "joint", 4] == 4
    assert rows["long", 3, "late", "return", 1] == 4
    side = run_path(str(HERE / "orders.py"))
    assert side["check"]() == {
        "full ticket comparisons": 144, "dark": 48, "selected": 48, "control": 48,
        "short classification": 24, "long separated": 16,
    }
    answers = run_path(str(HERE / "answer.py"))["check"]()
    depth = run_path(str(HERE / "depth.py"))
    assert depth["check"]() == (206, 70, 108)
    assert len(answers) == 14
    assert answers["through/0/late"] == (["driver"], [1, 1], [3, 3])
    assert answers["through/0/early"] == (["target"], [1, 1], [3, 3])
    assert answers["through/1/together"] == (["driver", "target"], [1, 3], [3, 3])


def test_lost_confirmation_and_wrong_bid():
    read = run_path(str(HERE / "read.py"))
    key = "0/3/hit/long/0"
    old = read["load"](read["ROUND"] / "books.json.gz")[key]
    good = read["load"](HERE / "books.json.gz")[key]["early"]
    row = deepcopy(good)
    del row["pages"]["2042"]
    with pytest.raises(AssertionError):
        read["read"](old, row, "long")
    row = deepcopy(good)
    row["tests"]["2037"][0][0][0] -= 1
    with pytest.raises(AssertionError):
        read["read"](old, row, "long")


def test_books():
    for name, digest in {
        "books": "9d4ce29ddb80db860cd9a086d2bf57aab76374d7e2de0a6b4aa9cf27e873a91f",
        "pilot": "47bd8a1a1ff2dc2ed08da6541c1b4d9ee3ac55038dfaaab8c56a2b73a99faa1e",
        "side": "f1b380ecf7b69aba3f9d3305e8bac8a4edbcd3db7b5d1addc51882366e5a8a44",
        "echoes": "71f4f776935e8a5a0abc45e0cb15ddd81bc02f60f7a04291b4ef77d58540c237",
    }.items():
        raw = gzip.decompress((HERE / f"{name}.json.gz").read_bytes())
        assert sha256(raw).hexdigest() == digest


@pytest.mark.skipif(sys.platform != "linux", reason="Native Linux replay")
@pytest.mark.parametrize("file", [
    "acquire.py", "side.py", "full.py", "echoes.py", "../echo_clocks/acquire.py",
])
def test_clearance_and_replay(file):
    subprocess.run([sys.executable, "-IB", str(HERE / file)], check=True)


def test_optical_memory():
    optical = HERE.parents[2] / "rest_pair/optical_x/two_analysers"
    model = run_path(str(optical / "dimension.py"))
    assert model["check"]() == (16, 15, 26)
    records = model["READER"]["load"](optical / "books.json.gz")
    table = model["answers"](records, 1)
    # A and B give the same AB output, but AC separates their blank inputs.
    for q in model["SETTINGS"]:
        assert table[1, 3, q] == table[2, 3, q]
    assert (table[1, 0, 5][1], table[2, 0, 5][1]) == (1, 0)
    # A later choice may not change the first observer's earlier answer.
    table[1, 3, 5] = (-1, table[1, 3, 5][1])
    with pytest.raises((AssertionError, ValueError)):
        model["count"](table)


def test_optical_originals_and_hidden_setting():
    optical = HERE.parents[2] / "rest_pair/optical_x/two_analysers"
    raw = gzip.decompress((optical / "pages.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "4d2af370b31cbfc6d251e0c99ade65d5336961fb4d9deeb5aecd9f2c35a11c24"
    pairs, limits = run_path(str(optical / "read_pages.py"))["check"]()
    assert sum(count for (_, resolved), count in pairs.items() if resolved) == 16
    assert limits == (24, 32)
    assert run_path(str(optical / "bit.py"))["check"]() == 96
    blind = run_path(str(optical / "blind.py"))
    assert blind["check"]() == 112
    ac = {"5": [32677859, 1]}
    assert blind["identify"](13, ac, True) == 1
    assert blind["identify"](13, ac, False) == 4


def test_recoil_at_intermediate_cut():
    joint = HERE.parents[3] / "joint/pair_line/return_scan/speed/radar/coast_gate"
    cut = run_path(str(joint / "marked_clock/repeated_return/cut.py"))
    assert cut["check"]() == (58, 961)
    cone = run_path(str(joint / "marked_clock/repeated_return/cone.py"))
    assert cone["check"]() == 336
    fifth = joint / "marked_clock/repeated_return/bearings/fifth"
    raw = gzip.decompress((fifth / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "ceb91c6f2d28604e720a720692e8b39df131518f394fd5bfe6871580c772f873"
    assert run_path(str(fifth / "read.py"))["check"]() == (56, 13)


def test_two_masked_paths_and_local_dates():
    root = HERE.parents[2] / "rest_pair/optical_x/two_analysers/fork"
    for filename, digest in {
        "books": "f6ca32375a16843a00bcabf2bf05bfc8ca7cdb9c8b9bd3d68b1cfa96a63922cf",
        "clock": "7b66e2aa6437e0728f2bef96432d99672825856c84cf09f91d6879826152a65d",
    }.items():
        assert sha256(gzip.decompress((root / f"{filename}.json.gz").read_bytes())).hexdigest() == digest
    replay = run_path(str(root / "read.py"))
    assert replay["check"]() == {
        "common": 576, "complementary": 96, "dark": 96,
        "separate": 12, "distinct origins": 2, "unique words": 240,
        "unique pages": 424, ("errors", 0): 0, ("errors", 1): 192, ("errors", 2): 72,
    }
    assert replay["clock_check"]() == {(6, 7): 18, (6, 8): 2}
    assert replay["matched_levels"]() == 202
    assert replay["candidates"](3, 13) == {1}
    assert replay["candidates"](3, 3) == {1, 2}
    # A missing clock word changes the date even if the recovered marks agree.
    raw = "0303030303031d036c78037b79"
    assert replay["date"](raw) == [(6, 3), (7, 13)]
    with pytest.raises(AssertionError):
        replay["date"](raw[2:])
    # A coincident slot in a forged receipt cannot replace the signed inlet.
    with pytest.raises(AssertionError):
        replay["incoming"]("1d6d787b79")


def test_common_reading_at_both_stops():
    root = HERE.parents[2] / "rest_pair/optical_x/mobile_meter/centre"
    raw = gzip.decompress((root / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "efe4efcc4cb05a87ccb1d068160434915923d0639ebc24f884564622af1f9eed"
    reader = run_path(str(root / "read.py"))
    outcomes = reader["check"]()
    assert len(outcomes) == 30
    assert [outcomes[n, "stop"] for n in range(7, 11)] == [14745, 14776, 14776, 14776]
    assert outcomes[9, "remove"] == 14746

    # Count the recurrent configurations independently by the previous-door test.
    c = reader["C"]
    workers, edges = c["WORK"], c["EDGES"]
    remaining = set()
    for x in range(c["COUNT"]):
        previous = {u: edges[u][x // c["UNITS"][u] % 3 - 1] for u in workers}
        for u in workers:
            seen = set()
            while u in previous and u not in seen:
                seen.add(u)
                u = previous[u]
            if u in seen:
                break
        else:
            remaining.add(x)
    assert len(remaining) == 11880
    for table in c["decoder"]():
        assert set(table.values()) == remaining

    # Two equal totals need not be the same word. Check both receivers directly.
    import json
    trials = json.loads(raw)["1/6"]["cuts"]
    for i, (v, source, tag) in enumerate(c["READERS"]):
        signal, marker = (bytes([c["R"]["SLOT"](u, v)]) for u in (source, tag))
        base = bytes.fromhex(trials["7"]["stop"][1][str(v)])
        cleared = bytes.fromhex(trials["9"]["remove"][1][str(v)])
        assert base.count(signal) == cleared.count(signal)
        assert base.count(marker) == cleared.count(marker) == 384
        assert base != cleared
        with pytest.raises(AssertionError):
            reader["read"](i, base[:-1].hex())
        with pytest.raises(AssertionError):
            reader["read"](i, (signal * 2 + base).hex())
    # Corrupt the full book at an unobserved payer, leaving the two readings alone.
    row = json.loads(raw)["1/6"]
    row["cuts"]["7"]["stop"][1]["33363969"] += "00"
    anchor = reader["M"]["load"](root.parent / "books.json.gz")["1/4"]
    with pytest.raises(AssertionError):
        reader["campaign"](row, anchor, 6, c["quotient"]())


def test_two_clock_coincidences_on_the_actual_flight():
    root = HERE.parents[2] / "rest_pair/optical_x/mobile_meter/centre"
    for filename, digest in {
        "clocks": "4df94c2dfdab277f26a3688f05e9ce5eacb39591f95edfc4403b8becc958fbcd",
        "combined": "434534a65b8cd6c5cc2d377281dd1248cd7938280eeb2a9c5bd6e9f6fbcb9324",
    }.items():
        raw = gzip.decompress((root / f"{filename}.json.gz").read_bytes())
        assert sha256(raw).hexdigest() == digest
    replay = run_path(str(root / "clock_read.py"))
    answers = replay["check"]()
    assert len(answers) == 25
    assert answers[33363969, 216] == answers[33360896, 576] == (0, 256, 6)
    assert replay["combined"](0, 0, 144) == 0
    assert replay["combined"](0, 0, 1) != 0
    assert replay["combined"](0, 0, 0) == 0
    with pytest.raises(AssertionError):
        replay["period_word"]("03" * 309, 144)

    # The signal orders after warm-up match directly, even without the decoder.
    import json
    stop = json.loads(raw)["-1/6"]["cuts"]
    a, b = stop["8"]["217"], stop["9"]["577"]
    for v in ("33360898", "33363999"):
        assert a[0][1][v] == b[0][1][v] != stop["9"]["576"][0][1][v]
    for column in (1, 2):
        def repeating(slot):
            word = bytes.fromhex(slot[column][2]["32676864"])
            mark = bytes([replay["slot"](replay["K"], replay["O"])])
            return word.split(mark, 21)[-1]
        assert repeating(a) == repeating(b) != repeating(stop["9"]["576"])


def test_continuous_income_and_aperture_control():
    import json
    root = HERE.parents[2] / "rest_pair/optical_x/mobile_meter/centre"
    raw = gzip.decompress((root / "continuous.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "9524fb0054bded8fa8429e783bcd2dc74ff3bb1b9e9826bf4e9a0073e14dbb3f"
    replay = run_path(str(root / "continuous_read.py"))
    assert replay["check"]() == 72
    trial = json.loads(raw)["1/6"]["trials"]
    for i, (v, s, _) in enumerate(replay["READERS"]):
        def incoming(name):
            return bytes.fromhex(trial[name]["pages"][str(v)])
        signal = bytes([replay["R"]["SLOT"](s, v)])
        assert incoming("577").count(signal) - incoming("217").count(signal) == (88, 8)[i]
        assert incoming("empty").count(signal) == incoming("at Y").count(signal)
        assert incoming("empty") != incoming("at Y")
        assert incoming("three") == incoming("other")
        with pytest.raises(AssertionError):
            replay["income"](i, incoming("at Y")[:-1].hex())
    with pytest.raises(AssertionError):
        replay["solve"](41, 20)


def test_continuous_resident_withdrawals_and_missing_word():
    centre = HERE.parents[2] / "rest_pair/optical_x/mobile_meter/centre"
    check = run_path(str(centre / "vacancies.py"))
    assert check["check"]() == 8

    # Exercise a distinct opening and do not refill the removed P resident.
    r = check["READER"]
    cycle = r["BASE"]["C"]
    far = r["R"]["FAR"]
    units = cycle["UNITS"]
    state = 479
    for _ in range(386):
        state = cycle["pay"](state, far)[0]
    assert state == 30389
    vacancy = r["P"]
    words = [0, 0]
    for _ in range(384):
        u = far
        while u in units and u != vacancy:
            place = units[u]
            side = state // place % 3
            state += place if side < 2 else -2 * place
            u = r["EDGES"][u][side]
        if u == vacancy:
            vacancy = None
        for i, (v, _, _) in enumerate(r["READERS"]):
            words[i] = 4 * words[i] + int(u == v)
    tables = cycle["decoder"]()
    assert vacancy is None and state == tables[0][words[0]] == 13202
    assert words[1] not in tables[1]


def test_six_parallel_weak_inputs():
    """Construct the input in 64 dimensions and apply the paper's matrices directly."""
    import numpy as np

    weak = run_path(str(HERE / "weak.py"))
    assert weak["check"]() == {"bcaa": 68, "acba": 68, "baca": 34, "abca": 34}
    faces = run_path(str(Path(__file__).parent / "screen.py"))["FACES"]
    graph = np.zeros((12, 12))
    for a, b, c in faces:
        graph[a, b] = graph[b, c] = graph[c, a] = 1
    values, basis = np.linalg.eigh(graph)
    axes = basis[:, np.isclose(values, -np.sqrt(5))]
    axes = axes / np.linalg.norm(axes, axis=1, keepdims=True)
    identity = np.eye(2)
    pulses = []
    for x, y, z in axes:
        projector = (identity + [[z, x-1j*y], [x+1j*y, -z]]) / 2
        click = identity + (np.exp(-1j*np.pi/6) - 1) * projector
        pulses.append(np.linalg.matrix_power(click, 6))

    # Column labels are orthogonal passive reference states. The exposed
    # state is fixed once, before choosing a chart or a word.
    singlet = np.array([0, 1, -1, 0]) / np.sqrt(2)
    columns = []
    for j, weight in enumerate(weak["WEIGHTS"]):
        k = 2*j
        for ones in range(k+1):
            v = np.array([i.bit_count() == ones for i in range(2**k)], dtype=float)
            v /= np.linalg.norm(v)
            for _ in range((6-k)//2):
                v = np.kron(v, singlet)
            columns.append(v * np.sqrt(weight / (sum(weak["WEIGHTS"]) * (k+1))))
    state = np.array(columns).T
    assert state.shape == (64, 16)
    turns = [f[s:] + f[:s] for f in faces for s in range(3)]
    assert len(set(turns)) == 60
    for face in turns:
        motors = dict(zip("abc", (pulses[u] for u in face)))
        outputs = []
        products = []
        for word in ("bcaa", "acba", "abca", "baca"):
            unitary = identity
            for door in word:
                unitary = motors[door] @ unitary
            products.append(unitary)
            pair = np.kron(unitary, unitary)
            triple = np.kron(pair, unitary)
            outputs.append((np.kron(triple, triple) @ state).ravel())
        frame = np.array(outputs)
        np.testing.assert_allclose(frame @ frame.conj().T, np.eye(4), atol=1e-11, rtol=0)
        chances = [abs(singlet @ np.kron(u, products[0]) @ singlet)**2 for u in products]
        np.testing.assert_allclose(chances, [1, .31110835056, .02489164944, .36],
                                   atol=1e-10, rtol=0)
