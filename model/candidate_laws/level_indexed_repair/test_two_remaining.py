"""Regression tests for the two door readings and for independent pair tracking."""

import gzip
import json
from pathlib import Path
from runpy import run_path

import pytest


HERE = Path(__file__).parent / "experiments/collective_current/two_remaining"


def read_book(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def test_blind_counts():
    audit = run_path(str(HERE / "read.py"))["audit"]
    for held, issues, meetings in [(False, 2021, 1), (True, 1537, 2)]:
        scores = audit(held)
        assert scores["issues"] == issues
        assert scores["receipts"] == issues - 24
        assert scores["meetings"] == meetings
        assert scores["compared"] == 40020


def test_small_edge_cut_makes_two_locations_ambiguous():
    decoder = run_path(str(HERE / "read.py"))
    # On a graph with a two-edge cut, one grant at each exit can
    # disappear in whole turns. Verify an explicit legal issue order.
    near = {0: [2, 3, -1], 1: [3, 2, -1], 2: [3, 1, 0], 3: [2, 0, 1]}
    stock, count = [2, 2, 1, 1, 0], [0] * 4
    for u in (0, 2, 3, 2, 1, 3, 0, 3, 1, 2, 0, 1):
        assert stock[u] > 1
        stock[u] -= 1
        stock[near[u][count[u]]] += 1
        count[u] += 1
    assert stock == [1, 1, 1, 1, 2] and count == [3] * 4
    with pytest.raises(ValueError, match="cut"):
        decoder["certify"](near)
    # Just one worker with three collector doors passes the check.
    decoder["certify"]({0: [-1, -1, -1]})
    assert decoder["recover"]({0: [-1, -1, -1]}, "1", "0") == ({0: 2}, {0: 2})


def test_retrospective_windows():
    audit = run_path(str(HERE / "meetings.py"))["audit"]
    for held, expected in [(False, [309, 16, 5, 22478]), (True, [376, 14, 1, 11334])]:
        rows = audit(held)
        assert [sum(r[k] for r in rows) for k in ("windows", "with_pair", "returns", "entries")] == expected


def test_prospective_books_and_independent_arms():
    live = run_path(str(HERE / "live.py"))
    data = read_book("live.json.gz")
    first, second = live["audit"](data)
    for result, entries, meetings, repeat, span in (
        (first, 47544, 30, 3, (4, 12)), (second, 220920, 29, 6, (6, 24))
    ):
        assert result["runs"] == 64
        assert result["entries"] == entries
        assert result["meetings"] == meetings
        assert result["repeated"] == repeat
        assert (result["min_span"], result["max_span"]) == span
    assert first["same_first"] + second["same_first"] == 9
    assert first["false"] + second["false"] == 30
    assert first["neither"] + second["neither"] == 55


def test_held_clock_cannot_change_after_forecast():
    live = run_path(str(HERE / "live.py"))
    one = read_book("live.json.gz")["1"]
    near = {int(u): r for u, r in one["near"].items()}
    row = one["rows"]["2942"]
    assert live["frozen"](live["predict"](near, row)) == row["forecast"]
    row["clocks"][sorted(near).index(67)] += 1
    assert live["frozen"](live["predict"](near, row)) != row["forecast"]


def test_notebook_payload_and_return_interval():
    reader = run_path(str(HERE / "interval.py"))
    early, counted = reader["report"]()
    assert dict(counted) == {1: 1, 2: 15}
    one = read_book("live.json.gz")["1"]
    near = {int(u): r for u, r in one["near"].items()}
    words = early["1/2942"]
    changed = bytearray.fromhex(words["67"])
    assert changed[0] & 7 >= 3
    changed[0] ^= 8
    words["67"] = changed.hex()
    with pytest.raises(AssertionError):
        reader["calibrate"](near, True, words)


def test_mirror_signs_and_missing_clock_group():
    reader = run_path(str(HERE / "mirror.py"))
    for offset in range(3):
        for start in range(3):
            mirrored = (offset + 1 - start) % 3
            for sent in range(4):
                taken = {(offset - start - i) % 3 for i in range(sent)}
                complement = {(mirrored + j) % 3 for j in range(3 - sent)}
                assert taken.isdisjoint(complement)
                assert taken | complement == {0, 1, 2}
                assert (mirrored + 3 - sent) % 3 == (offset + 1 - start - sent) % 3
    totals, details = reader["report"]()
    for level, issues, shift, same, late, complete, further in (
        (5, 312, 84, 4, 3, 8, 7),
        (202, 1104, 283, 7, 7, 12, 28),
    ):
        result = totals[level]
        assert result["transfers"] == issues
        assert result["shift_differences"] == shift
        assert result["meetings"] == result["together"] == same
        assert result["apart"] == late and result["repeated"] == 0
        assert result["complete"] == complete and result["further"] == further
    assert details[86038]["two"] == [[1, 2, 3, 3, 3, 3], [64131, 65175]]
    assert details[86038]["three"] == [[3, 3, 2, 3, 3], [64131, 65175]]


def test_unvisited_doors_and_withheld_pair():
    reader = run_path(str(HERE / "mirror.py"))
    turns, scores = reader["additional"]()
    assert len(turns) == 16 and sum(map(len, turns.values())) == 45
    assert turns[86034] == [32588, 32577]
    assert scores == {"held": 18, "issues": 372, "after_two": 300}
    level, _, group = next(row for row in read_book("mirror.json.gz") if row[1] == 86034)
    c = reader["chart"](level)
    sides = reader["first_issues"](c, group["first"][2]["high"])
    forecast = reader["from_issues"](c, sides, True)
    assert (32588, 32577) in forecast[10]
    del sides[32588]
    assert reader["from_issues"](c, sides, True) == forecast[:10]
    row = group["pair"][2]["low"]
    i = c.inside.index(c.home)
    row[i] = row[i][:2] + "03" + row[i][4:]
    with pytest.raises(AssertionError):
        reader["payments"](c, row, 0, 2)


def test_echo_bound_and_three_gap_control():
    reader = run_path(str(HERE / "replies.py"))
    assert reader["busy"]() == {
        (1, 2): 944, (1, 3): 44704, (2, 1): 54, (2, 2): 2072,
        (2, 3): 50504, (3, 1): 1, (3, 2): 68, (3, 3): 1079,
    }
    assert reader["sharp"]() == [
        (5, 2, 2035, 1940), (5, 3, 2035, 1940),
        (202, 2, 65181, 65170), (202, 3, 65181, 65170),
    ]


def test_exterior_recovers_hidden_intakes_and_counts_actual_returns():
    reader = run_path(str(HERE / "replies.py"))
    for repeat, totals in (
        (False, (5361, 14137, 40, 84, 44, 42, 66)),
        (True, (5365, 14143, 39, 85, 40, 40, 55)),
    ):
        result, _ = reader["ordinary"](repeat)
        assert result["tests"] == result["complete"] == 102
        assert result["paths_only"] == 93
        assert result["hands_3"] == result["full_turns"]
        assert result["silent"] == result["return_2"]
        assert result["unchecked_silent"] == 0
        assert tuple(result[k] for k in (
            "intakes", "receipts", "naive_wrong", "hands_1", "silent",
            "calibrated_silent", "untraced",
        )) == totals

    seed, _, pages = read_book("turnbacks.json.gz")[0]
    assert seed == 86063
    u = 123536
    rest = {v: reader["Ledger"](v, pages[str(v)])
            for v in reader["region"](u, 5) if v != u}
    (_, choices), _ = reader["placement"](rest, u)
    rows, = choices
    assert [t for t, _ in rows[21:24]] == [21, 22, 24]
    assert [sum(len(tags) for _, tags in rows[:i + 1]) for i in range(21, 24)] == [45, 47, 49]
    rest[u] = reader["Ledger"](u, pages[str(u)])
    with pytest.raises(AssertionError):
        reader["placement"](rest, u)
    for i, path in enumerate(([u, 129289, u], [u, 123633, 123592, 123633, u]), 21):
        assert reader["return_path"](rest, u, i, 10) == path
        assert reader["calibrated"](rest, path)


def test_identical_local_words_and_delay_freedom():
    report = run_path(str(HERE / "repeated_words.py"))["report"]
    rows = list(report())
    assert [row[:3] for row in rows] == [
        (86059, 129376, 105), (86065, 123596, 122), (86067, 129376, 73)
    ]
    assert all(row[3][0][0] == "forced" for row in rows)
    assert rows[0][3][1][0] == "forced"
    assert rows[1][3][1] == ("forced", 73)
    assert rows[2][3][1] == ("ambiguous", ("2", "33/8"))
    extra = run_path(str(HERE / "repeated_words.py"))["transfer"]
    seed, (status, size) = next(extra())
    assert seed == 86057 and status == "forced" and size > 0


def test_six_sums_recover_all_bounded_patterns():
    from itertools import product

    reader = run_path(str(HERE / "moments.py"))
    sites = ((0, 0), (2, 1), (-1, 1), (-1, -2), (1, -1), (-2, -1), (1, 2))
    names = {z: i for i, z in enumerate(sites)}
    weights = [reader["weight"](*z) for z in sites]
    short = set()
    for readings in product(range(4), repeat=7):
        truth = tuple(i for i, d in enumerate(readings) for _ in range(d))
        key = reader["total"](weights[i] for i in truth)
        short.add(key[:5])
        assert reader["complete"](key, names) == truth
    assert len(short) == 11470
    # The two alternating triples and three at the centre.
    for sign, ids in ((3, (1, 2, 3)), (-3, (4, 5, 6)), (0, (0, 0, 0))):
        assert reader["total"](weights[i] for i in ids) == (3, 0, 0, 0, 0, sign)
    # Six at the centre and one at each ring site cannot be separated.
    assert reader["total"](weights[1:]) == reader["total"]([weights[0]] * 6)


def test_full_plates_clean_transfers_and_later_tickets():
    reader = run_path(str(HERE / "moment_paths.py"))
    totals, _ = reader["report"]()
    for level, measurements, moves, visits in (
        (2, (33948, 6455, 33266, 1190, 336, 1), (112, 19, 21, 0, 3, 1, 0),
         (231, 223, 41, 23, 22, 84, 3, 0)),
        (202, (36432, 22365, 32963, 2675, 919, 15), (236, 62, 48, 6, 4, 2, 0),
         (537, 518, 116, 78, 54, 227, 6, 1)),
    ):
        result = totals[level]
        assert result["full"] == result["panels"]
        assert tuple(result[k] for k in (
            "full", "units", "decoded", "pairs", "first_tie", "triple_tie"
        )) == measurements
        assert tuple(result["survived_" + str(i)] for i in range(7)) == moves
        assert result["eligible"] == result["off_front"]
        assert result["met"] == result["split_again"]
        assert tuple(result[k] for k in (
            "tested", "from_launch", "eligible", "tight", "between", "verified", "censored", "met"
        )) == visits
        assert result["distinct"] == sum(moves)


def test_reunion_response_and_unguided_outside_ticket():
    reader = run_path(str(HERE / "reunion.py"))
    raw = read_book("reunion.json.gz")
    totals, table = reader["score"](raw)
    assert totals == {"words": 3096, "cuts": 1296}
    assert [key for key, row in table.items() if row[2] == 120] == [
        "earlyR", "earlyLR", "nextLR", "lateLR"
    ]
    assert table["earlyLR"][0] == ("201", "20", "12")
    assert table["lateLR"][0] == ("120", "120", "120")
    assert table["nextLR"][0] == ("120", "12", "012")
    # Keep the number of receipts but change the outside payer.
    raw["copies"]["earlyR"][4]["129330"] = "0405"
    with pytest.raises(AssertionError):
        reader["score"](raw)


def test_ordinary_books_fix_the_comparison_without_lab_cuts():
    reader = run_path(str(HERE / "align.py"))
    totals, (rank, path, credits) = reader["report"]()
    for level, direct, all_groups, mistakes, entries in (
        (2, 191321, 191321, 640, 494906), (202, 272740, 272894, 3834, 678512)
    ):
        result = totals[level]
        assert result["direct"] == direct
        assert result["intakes"] == result["identified"] == all_groups
        assert result["books"] == result["known"]
        assert result["events"] == result["matched"] == entries
        assert result["wrong"] == mistakes
    assert totals[202]["unplaced"] == 13
    assert totals[202]["original"] == totals[202]["extra_2"] == 22
    assert totals[202]["extra_1"] == 20
    assert rank == 76 and credits == [108, 110, 113, 114]
    assert len(path) == 5
    assert path[0] == [(123598, 123595), (123598, 123597)]
    assert path[-1] == [(123598, 123597), (123608, 123597)]


def test_a_shared_ticket_requires_the_same_label():
    reader = run_path(str(HERE / "align.py"))
    near = {0: (1, -1, -1), 1: (0, -1, -1)}
    words = {0: bytes([0, 1, 2, 3]), 1: bytes([3, 0, 1, 2])}
    dates, _, _ = reader["align"](near, words)
    assert dates == {0: [1, 1, 1, 2], 1: [1, 2, 2, 2]}
    with pytest.raises(AssertionError):
        reader["align"](near, {**words, 1: bytes([11, 0, 1, 2])})


def test_hidden_arrivals_exhaust_all_directions_and_preserve_ties():
    reader = run_path(str(HERE / "hidden.py"))
    full = (123597, 123608, 123612, 123615, 129330)
    for fresh, counts, required in (
        (False, (103, 17, 29, 102, 34, 6), full),
        (True, (120, 24, 12, 100, 42, 10), (123597, 123608, 123615, 129330)),
    ):
        result, table, needed = reader["report"](fresh)
        assert not result["unplaced"]
        assert result["tests"] == 132 and result["future_intakes"] == 48
        assert tuple(result[k] for k in (
            "unique", "short", "ties", "all_three", "fixed_intakes", "short_intakes"
        )) == counts
        assert needed == required
        if not fresh:
            assert table[86103, 76] == (81, 11, 2, 0)
            assert table[86103, 80] == (81, 11, 4, 0)
            assert all(table[s, 100] == (27, 0, 0, 0) for s in range(86101, 86107))
        else:
            assert table[86107, 76] == (594, 6, 0, 8)


def test_same_exterior_different_next_contacts():
    reader = run_path(str(HERE / "hidden.py"))
    _, hidden, _, panel = reader["chart"]()
    seed, _, _, pages = read_book("hidden.json.gz")[0]
    assert seed == 86107 and hidden.isdisjoint(panel)
    # Physically omit all inside records and discard every future entry.
    public = reader["public_prefix"]({str(u): pages[str(u)] for u in panel}, panel, 76)
    candidates, scores = reader["solve"](public, 76)
    assert scores["excluded"] + scores["kept"] == 3**10
    assert {h[76][123598] for _, h in candidates} == {
        (123593, 123595), (123593, 123597), (123593,)
    }
    # Even disclosure of the other nine initial reports leaves the
    # centre choice undecided. Opening side 1 selects the observed response.
    first = {u: next(k for k in bytes.fromhex(pages[str(u)][0]) if k < 3) for u in hidden}
    assert first.pop(123608) == 1
    with pytest.raises(AssertionError):
        reader["with_reports"](first, 76, candidates)
    for turn, contact in ((1, 123597), (2, 123595)):
        result = reader["with_reports"](first | {123608: turn}, 76, candidates)
        assert result[0][123598] == (123593, contact)
