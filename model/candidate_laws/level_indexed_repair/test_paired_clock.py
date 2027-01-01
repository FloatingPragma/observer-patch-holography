"""Travelling and stationary pairs under level-indexed repair v0.1."""

from itertools import product
from pathlib import Path
from runpy import run_path

import pytest


HERE = Path(__file__).parent / "experiments" / "collective_current" / "phase_transport"
C = run_path(str(HERE / "paired_clock" / "catalogue.py"))
R = run_path(str(HERE / "paired_clock" / "read.py"))


@pytest.mark.parametrize("m", [2, 4])
def test_complete_stripe_words(m):
    # Compare against a separate enumeration of the two consecutive deliveries.
    expected = set(C["ROUTES"]["family"](m))
    actual = []
    for table, weight in C["tables"](m):
        actual.extend(tuple(row[i:]+row[:i] for row in table) for i in range(weight))
    assert set(actual) == expected
    assert len(actual) == len(expected)


def test_stationary_joint_issue_keeps_the_previous_advance():
    frames = R["frames"](3, 10)
    s = R["LAB"]["S"]
    ordinary = R["LAB"]["TABLE"][1][s[1] % 8][1]
    assert (ordinary, frames[1][s], frames[3][s]) == (1, 1, 2)
    assert ordinary+frames[3][s]-frames[1][s] == 2


def test_all_reunions_on_both_supplied_tables():
    six = run_path(str(HERE / "moving.py"))["TABLE"]
    eight = R["LAB"]["TABLE"]
    for table in (six, eight):
        m = len(table[0])
        for sign in (-1, 1):
            # Independent of the recurrent-state pruning. Follow every split.
            paths = {}
            for start in product(range(4), range(m)):
                t, b = start
                path = []
                while (t, b) not in path:
                    path.append((t, b))
                    result = C["reunion"](table, sign, t, b)
                    if result is None:
                        break
                    n, dx, dy = result
                    t, b = (t+n) % 4, (b+dy) % m
                else:
                    if start == (t, b) == min(path):
                        walks = [C["reunion"](table, sign, *x) for x in path]
                        paths[tuple(path)] = tuple(map(sum, zip(*walks)))
            assert paths == C["cycles"](table, sign)
            if sign < 0:
                assert not paths
            elif m == 6:
                assert paths == {((0, 0),): (8, 3, 0)}
            else:
                assert paths == {((1, 2),): (8, -3, 0), ((1, 6),): (4, 0, 0)}


@pytest.mark.parametrize("m,counts", [
    (2, (128, 0, 0, 0)),
    (4, (1056, 1440, 0, 0)),
    (6, (15008, 44976, 48, 0)),
    (8, (228768, 1246944, 832, 320)),
])
def test_rest_and_flight(m, counts):
    cases, periods = C["survey"](m)
    assert tuple(cases[a, b] for b, a in product((False, True), repeat=2)) == counts
    assert all(k == 1 and y == 0 for k, n, x, y in periods)
    flights = counts[2]+counts[3]
    assert periods[1, 8, 3, 0] == periods[1, 8, -3, 0] == flights//2


def test_prepared_readers():
    stats = R["audit"]()
    for level, openings, books, forecasts, paths in (
            (5, 36, 684, 36, 14), (202, 301, 25585, 1806, 435)):
        assert stats[level, "openings"] == openings
        assert stats[level, "books"] == books
        assert stats[level, "predicted"] == forecasts
        assert stats[level, "path"] == paths
        assert not stats[level, "unresolved"]


def test_remote_parity_and_radar_conventions():
    data = run_path(str(HERE / "paired_clock" / "radar.py"))
    stats = data["compare"]()
    for case, n, correct, hits in (
            ("original", 178, 82, (684, 768, 684)),
            ("held", 118, 22, (324, 768, 324)),
            ("off", 128, 0, (384, 768, 384))):
        assert stats[case, "windows"] == n
        assert tuple(stats[case, i] for i in range(3)) == hits
        assert stats[case, "fixed", True] == correct
        cross = (12, 12, 12) if case == "off" else (11, 12, 12)
        assert stats[case, "cross", cross] == n
    assert stats["original", "first", (12, 12, 12)] == 148
    assert stats["original", "first", (11, 12, 12)] == 30


def test_a_closed_intake_is_required():
    radar = run_path(str(HERE / "paired_clock" / "radar.py"))
    partial = ((None, "0304", [1, 3]), (None, "", [0, 0, 2]))
    assert radar["read"](partial, 3) == (2, 2, None)
    with pytest.raises(AssertionError, match="no confirming debit"):
        radar["gate_count"]("030405", 3)
    with pytest.raises(AssertionError, match="inside an intake"):
        radar["gate_count"]("0304050003040500", 5)


def test_minimal_pulse_by_forward_enumeration():
    from functools import lru_cache
    from itertools import combinations_with_replacement

    bound = run_path(str(HERE / "paired_clock" / "release.py"))
    assert bound["audit"]() == [(10, 2, 8), (6, 1, 7), (7, 1, 6), (9, 3, 5)]
    table = R["LAB"]["TABLE"]
    routes = C["ROUTES"]
    layers = bound["ancestors"]()

    @lru_cache(None)
    def destination(t, x, second):
        # Remove the last positive branch first, then use negative branches.
        j = bound["REST"][t][x] - int(second)
        return routes["walk"](table, 1 if j > 0 else -1, t, x, j in (-1, 2))

    # Every nine-step ancestor lies in this finite backward contact cone.
    # Check every pair forwards without the pruning by intermediate targets.
    for t in range(4):
        sites = set(bound["erased"](t+9))
        for k in range(t+8, t-1, -1):
            sites = {routes["add"](x, s, 2*(k % 2)-1)
                     for x in sites for s in routes["step"]}
        found = set()
        for pair in combinations_with_replacement(sorted(sites), 2):
            x, y = pair
            for k in range(t, t+9):
                x, y = destination(k % 4, x, False), destination(k % 4, y, x == y)
            if tuple(sorted((x, y))) == bound["erased"](t+9):
                found.add(pair)
        assert found == layers[t]


def test_release_on_the_empty_control():
    from collections import Counter
    from functools import lru_cache
    from itertools import combinations_with_replacement

    check = run_path(str(HERE / "paired_clock" / "control.py"))
    assert check["audit"]() == [
        (117, 211, 3, 15), (55, 89, 2, 9), (98, 79, 5, 5), (113, 87, 14, 2)]
    bound = check["BOUND"]
    rest = bound["REST"]
    table = R["LAB"]["TABLE"]

    @lru_cache(None)
    def walk(t, sign, x, j):
        return C["ROUTES"]["walk"](table, sign, t, x, j)

    def advance(t, counts):
        out = Counter()
        for x, n in counts.items():
            sign = 1 if n > 0 else -1
            for j in range(abs(n)):
                out[walk(t % 4, sign, x, j)] += sign
        return out

    # Instead of taking preimages, scan the box containing all eight-step cones.
    for t, layer in enumerate(bound["ancestors"]()):
        for d in layer:
            negative = Counter()
            negative.subtract(d)
            targets = []
            for k in range(t, t+9):
                targets.append(set(rest[k % 4]) | set(-negative))
                negative = advance(k, negative)
            assert all(max(abs(i), abs(j)) <= 10 for group in targets for i, j in group)
            pool = []
            for start in product(range(-18, 19), repeat=2):
                if start in d:
                    continue
                x = start
                for h, sites in enumerate(targets):
                    if x in sites:
                        pool.append(start)
                        break
                    x = walk((t+h) % 4, 1, x, 0)
            assert pool == check["pool"](t, d)
            for a in combinations_with_replacement(pool, 2):
                expected = check["compare"](t, d, a)
                if expected == "loss":
                    continue
                blank = Counter(a)
                blank.subtract(d)
                loaded = blank.copy()
                loaded.update(rest[t])
                meetings = []
                for h in range(41):
                    if h >= 24 and len(+loaded) == 1:
                        gate, = +loaded
                        meetings.append(((t+h) % 4, gate[1] % 8, blank[gate]))
                    blank = advance(t+h, blank)
                    loaded = advance(t+h, loaded)
                if expected == "apart":
                    assert not meetings
                elif expected == "rest":
                    assert len(meetings) >= 4 and all(m[:2] == (1, 6) for m in meetings)
                else:
                    assert len(meetings) >= 2 and set(meetings) == {(1, 2, 1)}


T = run_path(str(HERE / "paired_clock" / "transfer.py"))


def test_transfer_by_actual_issue_lists():
    from collections import Counter

    T["prove"]()
    lab = T["LAB"]
    directions = ((1, 0), (0, 1), (-1, -1))

    def visit(t, x, f):
        h, n = lab["first"](t, x)
        # Issue on the actual cyclic hand, including the previous visit's offset.
        prev = f[t-2][x]
        k = n+f[t][x]-prev
        sign = 1-2*(t % 2)
        for j in range(k):
            dx, dy = directions[(h+prev+j) % 3]
            yield x[0]+sign*dx, x[1]+sign*dy

    base = lab["frames"](0, 27)
    # Verify that one repeating tile gives the next ordinary payment counts.
    for t, y in product(range(4), range(8)):
        sign = 1-2*(t % 2)
        x = ((1-t % 2-y) % 3, y)
        neighbours = [(x[0]-sign*i, y-sign*j) for i, j in directions]
        assert sum(x in visit(t, p, base) for p in neighbours) == lab["first"](t+1, x)[1]

    for q in range(128):
        f = lab["frames"](q, 27)
        for t in range(-8, 27):
            delta = Counter()
            for x in set(f[t-2]) | set(f[t]):
                delta.update(visit(t, x, f))
                delta.subtract(visit(t, x, base))
            delta.update(f[t-1])
            assert delta == f[t+1]
        a, b, l, m, n, u, v = (q >> j & 1 for j in range(7))
        main = max(0, min(u+v-n*(1-u), a+b+2*u+v-l-m-n))
        assert main == T["scatter"](q)[1] == f[11][T["M"]]


@pytest.mark.parametrize("later", [False, True])
def test_six_local_outputs_and_remote_gate_limits(later):
    stats = T["audit"](later)
    gates = T["M"], T["N"], T["P"]
    for level in (5, 202):
        expected = 116 if later else 188
        assert stats[level, "cases"] == expected
        assert stats[level, "swaps"] == (30 if later else 42)
        agreement = (expected,)*3 if level == 202 else (
            (116, 93, 53) if later else (188, 147, 95))
        assert tuple(stats[level, "agreed", x] for x in gates) == agreement
        assert all(not stats[level, "missing", x] for x in gates)
        for x in (gates if level == 202 else gates[:1]):
            assert stats[level, "paths", x] == (63 if later else 93)
        if not later:
            assert stats[level, "control"] == 64
            assert stats[level, "old"] == (159 if level == 5 else 188)
            assert stats[level, "missing"] == (94 if level == 5 else 0)
            assert tuple(stats[level, "end", x] for x in gates) == (
                (24, 18, 6) if level == 5 else (24, 24, 24))
            assert stats[level, "pilots"] == (12 if level == 5 else 15)
            assert tuple(stats[level, "pilot", x] for x in gates) == (
                (6, 0, 6) if level == 5 else (15, 10, 0))


@pytest.mark.parametrize("later", [False, True])
def test_turning_one_hand_reveals_which_input(later):
    stats = T["changed_reader"](later)
    n = 128 if later else 64
    for level in (5, 202):
        assert stats[level, "012"] == stats[level, "12"] == n//2
        assert stats[level, "distinct"] == 6
        expected = (n, n, n) if level == 202 else (
            (128, 106, 68) if later else (64, 54, 36))
        assert tuple(stats[level, x] for x in (T["M"], T["N"], T["P"])) == expected
    masks = [j for j in range(0, 128, 4)
             if T["turned_gate"](j+1) != T["turned_gate"](j+2)]
    assert masks == [44, 52, 68, 108, 116, 124]


def test_disjoint_routes_and_indistinguishable_gate_books():
    import gzip
    import json

    lab = T["LAB"]
    fields = [lab["frames"](q, 27) for q in range(128)]

    def additive(i, j):
        for t in range(-10, 28):
            combined = fields[i][t].copy()
            combined.update(fields[j][t])  # Counter addition would discard deficits
            if combined != fields[i | j][t]:
                return False
        return True

    assert [i for i in range(1, 64) if additive(i, 127-i)] == [15]
    assert all(not fields[15][t].keys() & fields[112][t].keys() for t in range(-10, 4))
    assert not fields[15][4]
    assert sum(additive(q & 15, q & 112) for q in range(128)) == 95
    assert not additive(4, 32)

    # Compare complete archived words, including the source bits omitted by the reader.
    panels = {}
    for key in ("FILE", "TEST"):
        for (level, rot, desc, q, anchor, short), _, _, words, _ in json.loads(
                gzip.decompress(lab[key].read_bytes())):
            if anchor or short or (rot, desc) not in ((0, False), (1, True)):
                continue
            width = lab["radius"](level, False, False)
            keep = lab["placement"](level, rot, 0, width)[1]
            panel = panels.setdefault((level, rot), {})
            assert q not in panel
            panel[q] = dict(zip(keep, words, strict=True))
    assert set(panels) == set(product((5, 202), (0, 1)))
    for panel in panels.values():
        reference = panel[127]
        tied = [q for q in range(128) if all(
            panel[q][x] == reference[x] for x in lab["GATES"])]
        assert tied == [112, 113, 114, 115, 117, 118, 119, 121, 122, 123, 127]
        assert panel[15][T["S"]] == reference[T["S"]]
        assert len(reference) == 201
        assert sum(panel[112][x] == word for x, word in reference.items()) == 185


def test_shortest_return_with_two_different_meeting_sites():
    circ = run_path(str(HERE / "paired_clock" / "circuit_bound.py"))
    assert circ["verify_tile"]() and circ["verify_trains"]()
    for period, counts in ((8, (27, 79)), (12, (472, 369, 817, 2620))):
        for other, visited in enumerate(counts, 3):
            assert circ["search"](period, other) == (False, visited)
    # The pruning must admit the explicit 16-step cycle.
    cells = circ["LAB"]
    fields = cells["offsets"](0, 3, 16)
    domains = {}
    for t in range(16):
        targets = []
        for x, v in fields[t].items():
            mask = cells["MASKS"][x[0] % 12, x[1] % 12]
            domains[x] = frozenset({mask})
            choices = circ["options"](x, t % 4, v == 2)
            move, = (ends for ends, permitted in choices.items() if mask in permitted)
            targets.extend(move)
        assert sorted(targets) == sorted(fields[t+1].elements())
        for x in domains:
            assert circ["possible"](x, domains)


@pytest.mark.parametrize("train", [False, True])
def test_circuit_clock_and_early_report(train):
    reader = run_path(str(HERE / "paired_clock" / "circuit.py"))
    stats = reader["audit"](train)
    for level in (5, 202):
        n = 288 if train else 432
        assert stats[level, "checks"] == n
        assert stats[level, "schedule"] == (n if level == 202 else (200 if train else 404))
        assert stats[level, "exceptions"] == (8 if train and level == 5 else 0)
        hits = (48, 72) if train else (24, 36)
        assert stats[level, "alarm", True, False, True] == hits[int(level == 202)]
        assert stats[level, "alarm", False, True, True] == (
            (40 if level == 5 else 72) if train else 0)
        if not train:
            assert stats[level, "return"] == (4 if level == 5 else 20)
            assert stats[level, "blanks"] == 8
            assert stats[level, "same C marks"] == (4 if level == 5 else 8)
            assert stats[level, "timed", 4] == (4 if level == 5 else 6)
        assert stats[level, "lag", 6] == ((48 if level == 5 else 56) if train else (
            12 if level == 5 else 14))
        assert stats[level, "censored"] == (0 if level == 5 else (16 if train else 4))


def test_empty_and_filled_circuit_references():
    from collections import Counter, deque

    ref = run_path(str(HERE / "paired_clock" / "circuit_reference.py"))
    sites, large = ref["filled"]()
    assert len(sites) == 23
    assert large == {(0, 0), (-2, 0), (-3, -3), (-5, -3)}
    required = ref["force"]()
    assert Counter(required.values()) == {1: 74, 2: 67, 3: 246}
    translates = ((0, 12), (-2, 12), (-12, 0), (-14, 0))
    assert all(required[x] == 3 for x in translates)

    # Asynchronous implication check without the rank table. For each new
    # incoming contact enumerate all four legal phase choices from the counts.
    lab = ref["LAB"]
    queue = deque()
    incoming = Counter()
    paid = set()
    forced = Counter()
    for x in (ref["A"], ref["B"]):
        for t in (sum(x) % 3, 2+sum(x) % 3):
            forced[x, t] = 3-lab["ordinary"](x, t)[1]
        queue.append(x)
    for _ in range(4000):
        x = queue.popleft()
        for t in (sum(x) % 3, 2+sum(x) % 3):
            h, n = lab["ordinary"](x, t)
            for i in range(forced[x, t]):
                if (x, t, i) in paid:
                    continue
                paid.add((x, t, i))
                y = lab["step"](x, h+n+i)
                a, b = (t+1) % 4, (t+3) % 4
                incoming[y, a] += 1
                c = lab["ordinary"](y, a)[1]
                fits = [(u, v) for u, v in product(range(4-c), range(1+c))
                        if 1 <= c+u-v <= 2 and u >= incoming[y, a] and v >= incoming[y, b]]
                assert fits
                for phase, values in zip((a, b), zip(*fits), strict=True):
                    if min(values) > forced[y, phase]:
                        forced[y, phase] = min(values)
                        queue.append(y)
        if all(forced[y, t] == 3-lab["ordinary"](y, t)[1]
               for y in translates for t in (sum(y) % 3, 2+sum(y) % 3)):
            break
    else:
        pytest.fail("both translated pairs of saturated sites were not reached")


def test_clock_patterns_in_return_books():
    study = run_path(str(HERE / "paired_clock" / "clock_pattern.py"))
    assert study["check"]() == {
        (202, 3): 4, (202, 6): 4, (202, 12): 24, (5, "excluded through 12"): 32,
    }

    # Expand the upper certificates. Date every retained receipt in sequence.
    # This check matches directed contacts without using the bound search.
    for design, books, marks in study["LAB"]["records"](True):
        if design[0] != 202:
            continue
        p = study["predicted"](design[-1] % 16)
        offsets = study["dates"](books, study["contacts"](books), marks, p)
        sends, receipts = {}, {}
        arrival = {}
        for x, word in books.items():
            credit = 0
            date = None
            for op in word:
                y = study["LAB"]["LAB"]["step"](x, op % 3)
                if op < 3:
                    sends.setdefault((x, y), []).append(date)
                else:
                    turn, place = divmod(credit, p)
                    new = offsets[x][place]+turn*len(books)*p
                    assert date is None or new > date
                    date = new
                    credit += 1
                    arrival[x, credit] = new
                    receipts.setdefault((y, x), []).append(new)
        for link, sent in sends.items():
            if link[1] in books:
                for start, stop in zip(sent, receipts[link], strict=True):
                    assert start is None or start < stop
        for pair in marks:
            for (x, _, seq), (y, _, _) in zip(pair, reversed(pair), strict=True):
                for i, j in enumerate(seq, 1):
                    assert not j or arrival[y, j] < arrival[x, i]


def test_twelve_transfers_if_ordinary_visits_can_skip_all_doors():
    from collections import Counter

    lab = run_path(str(HERE / "paired_clock" / "circuit_run.py"))
    rows = ("01 12 .. 12 22 ..", "02 .. 22 20 .. 00", ".. 22 21 .. 02 02",
            "12 02 .. 11 12 ..", "11 .. 11 11 .. 00", ".. 13 22 .. 02 01")
    tile = {(i, j): tuple(map(int, pair)) for i, row in enumerate(rows)
            for j, pair in enumerate(row.split()) if pair != ".."}

    def traffic(x, t):
        h, n = tile[x[0] % 6, x[1] % 6]
        return (h, n) if t % 4 < 2 else ((h+n) % 3, 3-n)

    step = lab["step"]
    for t in range(4):
        for x in tile:
            if sum(x) % 3 != t % 2:
                continue
            count = 0
            for i in range(3):
                h, n = traffic(step(x, i), t-1)
                count += (i-h) % 3 < n
            assert count == traffic(x, t)[1]

    pair = Counter({(0, 0): 2})
    meetings = {}
    for t in range(13):
        if len(pair) == 1:
            meetings[t], = pair
        following = Counter()
        for x, k in pair.items():
            h, n = traffic(x, t)
            assert n+k <= 3
            following.update(step(x, h+n+i) for i in range(k))
        pair = following
    assert meetings == {0: (0, 0), 9: (2, 2), 12: (0, 0)}
