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
