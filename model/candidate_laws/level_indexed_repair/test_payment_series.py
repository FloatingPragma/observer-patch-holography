"""Check both clock transfers independently, walking backwards through local pages."""

from collections import Counter
from copy import deepcopy
import csv
from functools import lru_cache
import gzip
import json
from pathlib import Path
from runpy import run_path

import pytest

ROOT = Path(__file__).parent / "experiments/particle_identification/duration/free_turns"


def records(name):
    raw = json.loads(gzip.decompress((ROOT / f"peer_{name}.json.gz").read_bytes()))
    return raw["cases"], {int(h): pair for h, pair in raw["chart"].items()}


def paths(row, chart):
    """Match issues to receipts and retain both paid histories without the reader."""
    received, issued, books = {}, {}, {}
    for key, word in row["books"].items():
        u = int(key)
        count = Counter()
        books[u] = []
        for i, op in enumerate(bytes.fromhex(word)):
            assert op < 6
            count[op] += 1
            v = chart[u][int(op >= 3)][op % 3]
            event = (u, v, count[op]) if op < 3 else (v, u, count[op])
            (issued if op < 3 else received)[event] = i
            books[u].append((op, event))
    assert set(received) == {e for e in issued if e[1] != 6452}

    def mark(event):
        home = event[1]
        at = received[event]
        end = at+1
        while end < len(books[home]) and books[home][end][0] >= 3:
            end += 1
        paid = row["paid"].get(str(home), "")
        funds = tuple(tuple(g) for g in row.get("fill", [])+row["grants"] if g[0] == home)
        return home, paid, funds, at, tuple(books[home][:end])

    @lru_cache(None)
    def back(start, event):
        if event == start:
            return [()]
        word = books[event[0]]
        at = issued[event]
        first = at
        while first and word[first-1][0] < 3:
            first -= 1
        if at-first >= 3:
            return []
        end = first
        while end < len(word) and word[end][0] < 3:
            end += 1
        routes = []
        cursor = first
        while cursor and word[cursor-1][0] >= 3:
            cursor -= 1
            parent = word[cursor][1]
            k = mark(parent), tuple(word[first:at+1]), min(end-first, 3), mark(event)
            routes.extend(pre+(k,) for pre in back(start, parent))
        return routes
    return back


def test_transfer_without_timing_modules():
    """The same two path differences survive even on longer record labels."""
    gate, end = (176, 221, 1), (178, 225, 1)
    x, y = (33, 52, 1), (79, 52, 1)
    u, v = (264, 215, 1), (260, 215, 1)
    t, q = {}, {}
    for index, (family, j, m, n) in enumerate((
        ("double", 7, 17, 7), ("double", 8, 18, 8),
        ("move", 7, 18, 7), ("move", 8, 19, 8),
        ("move", 5, 19, 5), ("fourth", 5, 20, 6),
        ("move", 6, 19, 6), ("fourth", 6, 20, 7),
    )):
        data, chart = records(family)
        walk = paths(data[f"{j}/{m}"], chart)
        first, = walk(x, y)
        other, = walk(u, v)
        assert t.setdefault(n, first) == first
        assert q.setdefault(m, other) == other
        routes = walk(gate, end)
        assert len(routes) == 3
        residual = []
        for inside in (first, other):
            arm, = (r for r in routes if Counter(r) >= Counter(inside))
            residual.append(Counter(arm)-Counter(inside))
        if index % 2 == 0:
            baseline = residual
        else:
            assert residual == baseline

    data, chart = records("common")
    for n in range(10, 14):
        i = int(n == 13)
        walk = paths(data[f"8/{n-9-i}/{i}/{i}"], chart)
        t[n], = walk(x, y)
    data, chart = records("refit")
    outer = None
    for key, row in data.items():
        n, m = map(int, key.split("/"))
        walk = paths(row, chart)
        route, = walk((170, 135, 1), (100, 135, 1))
        inside = Counter(t[n]+q[m])
        assert Counter(route) >= inside
        rest = Counter(route)-inside
        if outer is None:
            outer = rest
        assert rest == outer


def test_four_reporting_homes():
    """Require a different positive report at one and the same home in each pair."""
    s = run_path(str(ROOT / "peer_series_read.py"))
    for name in ("series", "refit"):
        data, chart = records(name)
        for a, b, home in (("10/17", "11/17", "184"), ("11/17", "12/17", "145"),
                           ("10/17", "10/18", "205"), ("10/19", "10/20", "160")):
            left, right = (data[key]["books"] for key in (a, b))
            assert {h for h in left.keys() & right.keys() if left[h] != right[h]} == {home}
            assert s["reading"](chart, right) == s["reading"](chart, left)+1
            with pytest.raises(KeyError):
                s["reading"](chart, {h: word for h, word in right.items() if h != home})


def test_two_clock_series():
    reader = run_path(str(ROOT / "peer_series_read.py"))
    reader["check"]()
    data, chart = records("refit")
    bad = deepcopy(data["10/17"])
    bad["cuts"]["215/2"]["arms"]["parked"]["suffix"] = bad["books"]
    with pytest.raises(AssertionError):
        reader["assay"](chart, bad)


def test_launch_rotations():
    d = run_path(str(ROOT / "peer_phase_read.py"))
    chart, *_ = d["Z"]["inputs"]()
    rows = d["P"]["new_cases"](chart, "phase", d["PHASE"])
    d["rotations"](chart, rows, d["earlier"](chart))


def test_two_clock_limits():
    checker = run_path(str(ROOT / "peer_series_limits.py"))
    checker["check"]()
    chart, *_ = checker["Z"]["inputs"]()
    cases = checker["load"](chart)
    rows = list(csv.reader((ROOT / "peer_lower.csv").read_text().splitlines()))[1:]
    rows[0][-1] = "0"
    with pytest.raises(AssertionError):
        checker["certificate"](chart, cases, rows)


def test_single_home_clock():
    reader = run_path(str(ROOT / "peer_guide_read.py"))
    reader["check"]()
    for name in ("guide", "joint"):
        cases, chart = records(name)
        for n in range(10, 14):
            for m in range(17, 21):
                requests = []

                def ask(r):
                    requests.append(r)
                    row = cases[f"{n}/{m}/{r}/2"]
                    tape = bytes.fromhex(row["books"]["12"])
                    # Reveal nothing after the first issue. No route or setup data.
                    return tape[:tape.index(chart[12][0].index(27))+1].hex()

                first = reader["read"](chart[12], ask)
                assert first == n+m-27
                assert requests == ([3] if first == 3 else [3, 1 if first < 3 else 5])
        with pytest.raises(ValueError):
            reader["order"](chart[12], "03")
        with pytest.raises(AssertionError):
            reader["order"](chart[12], "0301")


def test_joint_remainders_from_books():
    """Trace both payments back from 27, keeping all intake and funding details."""
    cases, chart = records("joint")
    single, _ = records("refit")
    solo = {}
    for r in range(7):
        back = paths(cases[f"solo/{r}"], chart)
        solo[r], = back((170, 131, 1), (10, 25, 1))
    fixed = {}
    for key, row in single.items():
        n, m = map(int, key.split("/"))
        r = n+m-27
        earlier = paths(row, chart)
        first, = earlier((264, 215, 1), (260, 215, 1))
        second, = earlier((33, 52, 1), (79, 52, 1))
        back = paths(cases[f"{key}/{r}/2"], chart)
        arms = back((131, 170, 1), (12, 27, 1))
        assert len(arms) == 2
        for size, inside in ((31, first+second), (3, solo[r])):
            arm, = (a for a in arms if Counter(a) >= Counter(inside))
            outside = Counter(arm)-Counter(inside)
            assert sum(outside.values()) == size
            assert fixed.setdefault(size, outside) == outside


def test_clock_baselines_from_backwards_paths():
    """Independently remove both inner returns, starting at each recorded destination."""
    x, y = (33, 52, 1), (79, 52, 1)
    u, v = (264, 215, 1), (260, 215, 1)
    start, finish = (100, 135, 1), (106, 143, 1)
    window, chart = records("window")
    short, fixed, tails = {}, {}, {}
    for key in ("1/last", "3/first", "3/both", "4/other"):
        walk = paths(window[key], chart)
        r, = walk(u, v)
        assert short.setdefault(2, r) == r
        for end in (y, v):
            arm, = walk(end, finish)
            assert tails.setdefault(end, arm) == arm

    data, chart = records("reroute")
    road = (85, 114, 151, 188, 147, 184, 145, 186, 149, 112, 141, 104,
            137, 102, 139, 106, 143, 182)
    for k in range(2, 18):
        h = road[k-1]
        for n in (1, 2):
            size = k+n-1
            row = data[f"{k}/{n}/{size}"]
            walk = paths(row, chart)
            tape = bytes.fromhex(row["books"][str(h)])
            assert sorted(chart[h][1][i-3] for i in tape[:2]) == sorted((road[k-2], road[k]))
            dest = chart[h][0][tape[2]]
            assert dest in chart
            routes = walk(start, (h, dest, 1))
            assert len(routes) == 2
            t, = walk(x, y)
            r, = walk(u, v)
            assert short.setdefault(size, r) == r
            for side, inside in enumerate((t, r)):
                full, = (Counter(a) for a in routes if Counter(a) >= Counter(inside))
                rest = full-Counter(inside)
                assert fixed.setdefault((k, side), rest) == rest
    data, chart = records("refit")
    for key, row in data.items():
        m = int(key.split("/")[1])
        turn, = paths(row, chart)(u, v)
        assert turn == short[m-2]


def test_two_baseline_bounds():
    reader = run_path(str(ROOT / "peer_arc_read.py"))
    reader["check"]()
    cases, chart = records("window")
    cases["1/last"]["prefix"] = cases["1/first"]["prefix"]
    with pytest.raises(AssertionError):
        reader["window"](chart, cases, {})

    limits = run_path(str(ROOT / "peer_arc_limits.py"))
    limits["check"]()


def test_clock_closure_without_launch_orders():
    """Trace both directions backwards. Use no information about elapsed time."""
    read = run_path(str(ROOT / "peer_ring_read.py"))
    read["check"]()
    data, chart = records("ring_match")
    reroute, other = records("reroute")
    arms, guides = Counter(), Counter()
    for key, coefficient in (("AA", 1), ("BB", -1), ("AB", 1), ("BA", 1), ("AA11", -2)):
        walk = paths(data[key], chart)
        start = (131, 168, 1)
        end = (73, 102, 1) if key in ("AB", "BB") else (139, 178, 1)
        both = walk(start, end)
        assert len(both) == 2
        for path in both:
            target = arms if path[0][-1][0] == 131 else guides
            target.update({k: coefficient*n for k, n in Counter(path).items()})
            if target is arms and key != "BB":
                case = "11/1/11" if key == "AA11" else "2/1/2"
                clock = paths(reroute[case], other)
                inside, = clock((264, 215, 1), (260, 215, 1))
                assert Counter(path) >= Counter(inside)
                target.subtract({k: coefficient*n for k, n in Counter(inside).items()})
    assert not any(guides.values())
    assert [n for n in arms.values() if n] == [1]*32


def test_same_payer_returns():
    read = run_path(str(ROOT / "peer_close_read.py"))
    read["check"]()
    # Independent backward walks. Count the intermediate receipts and check
    # the detour has been removed on just one path. Counts are not times.
    old, chart = records("close")
    short, other = records("trim")
    for key, row in short.items():
        before, after = paths(old[key], chart), paths(row, other)
        for p, h in ((170, 135), (264, 215), (217, 172), (211, 166)):
            start, end = (p, h, 1), (p, h, 2)
            a, = before(start, end)
            b, = after(start, end)
            homes = [term[-1][0] for term in a]
            if h == 166:
                i = homes.index(98)
                assert homes[i:i+4] == [98, 129, 98, 133]
                del homes[i+1:i+3]
            assert homes == [term[-1][0] for term in b]
    for key, row in old.items():
        if key.endswith("/stop"):
            back = paths(row, chart)
            for p, h in ((170, 135), (264, 215)):
                with pytest.raises(KeyError):
                    back((p, h, 1), (p, h, 2))


def test_paid_history_is_part_of_the_clock():
    read = run_path(str(ROOT / "peer_close_read.py"))
    period, chart = records("period")
    close, _ = records("close")
    for key, row in period.items():
        back = paths(row, chart)
        a, = back((170, 135, 1), (264, 215, 1))
        b, = back((170, 135, 2), (264, 215, 2))
        for path in (a, b):
            assert [step[0][0] for step in path] == [135, 174, 219, 264]
            assert [step[-1][0] for step in path] == [174, 219, 264, 215]
        for h in ("135", "174", "219", "264", "215"):
            word = bytes.fromhex(row["paid"][h])
            for trip in row["history"]:
                assert h not in trip["paid"]
                word += bytes.fromhex(trip["books"][h])
            tape = bytes.fromhex(row["books"][h])
            marks = [i for i, op in enumerate(tape) if op == tape[0]]
            assert marks == [0, 6]
            words = [word+tape[:i] for i in marks]
            assert words[0][-24:] == words[1][-24:]
            if h in ("135", "215"):
                assert words[0][-25] != words[1][-25]
            if h == "135":
                # A detector recognizing the full opening suffix can separate
                # the readings with one more entry than the matched window.
                flags = [w.endswith(words[0][-25:]) for w in words]
                assert flags == [True, False]
                # Apply the shift to one strict assignment of dates from the
                # actual passages, leaving the other four receivers unchanged.
                edges = read["K"]["edges"](chart, row)
                ranks = read["P"]["ranks"](chart, row["books"], edges)
                def span(p, u):
                    return 16*(ranks[p, u, 2]-ranks[p, u, 1])

                assert span(170, 135) == span(264, 215)
                assert span(170, 135)+flags[1]-flags[0] < span(264, 215)
        assert close[key]["books"] == row["books"]
    k = "10/17/two"
    for change in ("reset", "payment", "middle", "missing"):
        broken = deepcopy(period[k])
        if change == "reset":
            broken["history"][1]["paid"]["215"] = "04"
        elif change == "payment":
            broken["history"][2]["actions"][0][0][1] += 1
        elif change == "middle":
            broken["history"][0]["books"]["219"] = broken["history"][0]["books"]["174"]
        else:
            broken["history"].pop()
        with pytest.raises(AssertionError):
            read["warm_returns"](chart, broken, close[k])
