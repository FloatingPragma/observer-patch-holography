"""Short intakes on ordinary level-indexed repair, without intervention."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

import pytest


HERE = Path(__file__).parent / "experiments/collective_current/two_remaining"
testbed = run_path(str(HERE / "gap_transfer.py"))
reader, tracks = testbed["reader"], testbed["tracks"]


def test_whole_spheres_and_bounded_chart():
    totals, examples = tracks["survey"]()
    all_cases = sum(totals.values(), Counter())
    assert all_cases["starts"] == 5823
    assert [all_cases["witnesses", n] for n in range(3)] == [5802, 5901, 5766]
    assert [all_cases[k] for k in ("absent", "present", "blind_miss")] == [3870, 7797, 24]
    assert all_cases["moves"] == all_cases["paid"] == 1968
    assert all_cases["forced"] == 1953 and all_cases["return"] == 1829
    assert all_cases["gain"] == 79 and all_cases["two"] == 14
    assert [all_cases[k] for k in ("point", "point_paid", "wide")] == [256, 256, 299]
    assert [totals[key]["longest"] for key in totals] == [13, 34, 39, 10, 13]
    assert [totals[202, h]["joint_range"] for h in (3038, 3039)] == [4, 3]
    seed, path = examples[202, 3039, "single"]
    assert seed == 83104 and path[0] == (3039, 453) and path[-1] == (2864, 481)
    assert len(path) == 14


def test_complete_level_transfer():
    totals, examples = testbed["audit"]()
    for level, n, moves, new, length in [(5, 33, 14, 14, 1),
                                         (6, 376, 215, 47, 4),
                                         (7, 859, 545, 78, 5)]:
        row = totals[level]
        assert row["starts"] == n
        assert row["moves"] == row["return"] == row["paid"] == moves
        assert row["later"] == new and row["max_paid"] == length
    assert totals[7]["pairs"] == 42 and totals[7]["split"] == 3
    assert totals[7]["reunion"] == 0
    seed, path, payments = examples[7]
    assert seed == "83205" and len(path) == 6
    assert payments == [(32669, 42), (32644, 47), (32669, 44), (32658, 44), (32301, 52)]


def test_withhold_recipient_and_truncate_payer():
    raw = json.loads(gzip.decompress((HERE / "windows.json.gz").read_bytes()))
    books = testbed["decode"](raw["83205"]["words"]["7"])
    assert testbed["echo"](books) == [(41, 15, 41, 14, 43, 8), (43, 16, 43, 15, 46, 12)]
    x, y = 32658, 32669
    target = books.pop(y)
    # Reveal only the sender's history through credit 37.
    tape = bytes.fromhex(raw["83205"]["words"]["7"][str(x)])
    end = [k for k, b in enumerate(tape, 1) if b & 7 >= 3][36]
    books[x] = testbed["decode"]({x: tape[:end].hex()})[x]
    i = len(books[x].intakes) - 1
    assert not books[x].dispatch[i]
    actual = reader["predict"](books, x, i, y)
    assert actual == (False, {32644: 15, 32670: 13})
    j = reader["verify"](target, x, actual)
    assert target.intakes[j].credit == 41
    with pytest.raises(AssertionError):
        reader["verify"](target, x, (True, actual[1]))
    with pytest.raises(AssertionError):
        reader["verify"](target, x, (False, {32644: 15, 32670: 14}))
    assert reader["verify"](target, x, (False, {})) is None


def test_one_turn_can_cover_a_sign_change():
    # A return can keep both opposite residues close. The next
    # departure to the third station separates the earlier pair.
    near = {0: (1, 2), 1: (0,), 2: (0,)}
    q = {0: 1, 1: -1, 2: 1}
    route = [0, 1, 0, 2]
    assert tracks["reach"](route, near, q, 0) == 0
    assert tracks["reach"](route, near, q, 1) == 2


def test_forecast_with_the_meeting_book_removed():
    joint = run_path(str(HERE / "joint.py"))
    totals, _ = joint["audit"]()
    all_cases = sum(totals.values(), Counter())
    assert all_cases["starts"] == 722354 and all_cases["edge"] == 2
    assert [totals[level]["read"] for level in totals] == [7, 47, 31]
    assert all_cases["read"] == all_cases["shifted"] == 85
    assert all_cases["unequal"] == 83
    assert all_cases["witnesses", 2] == 57 and all_cases["witnesses", 1] == 6


def test_meetings_on_complete_sphere_windows():
    panel = run_path(str(HERE / "joint_transfer.py"))
    totals = panel["audit"]()
    assert [row["read"] for row, _ in totals.values()] == [4, 2, 2, 0, 4]
    new = sum((r for s, (r, _) in totals.items() if s != 83401), Counter())
    assert new["starts"] == 9696 and new["late"] == 1
    assert new["witnesses", 2] == new["shifted"] == 8
    for seed, pair in [(83402, [46, 47]), (83405, [48, 50])]:
        x, _, arms, _, _ = totals[seed][1][0]
        assert x == 123594 and arms[0].target == 123609
        assert [a.ordinal for a in arms] == pair


def test_signed_extent():
    audit = run_path(str(HERE / "joint_sign.py"))
    result = audit["audit"]()
    assert result["earlier"] == 24
    assert result["possible"] == 0 and result["larger_confirmed"] == 3
    assert result["confirmed", "zero"] == 19
    assert result["confirmed", "two"] == 1
    assert result["confirmed", "trail"] == 4
    assert result["same_centre"] == 0


def test_first_reunion_survives_withholding_37():
    joint = run_path(str(HERE / "joint.py"))
    with gzip.open(HERE / "gaps.jsonl.gz", "rb") as f:
        case = next(row for row in map(json.loads, f)
                    if row["settings"]["level"] == 2 and row["settings"]["seed"] == 83103)
    books = {int(h): reader["Book"](site) for h, site in case["sites"].items()}
    destination = books.pop(37)
    i = next(i for i, t in enumerate(books[0].intakes) if t.credit == 1354)
    arms = joint["forecast"](books, 0, i)
    assert [(a.second, a.ordinal) for a in arms] == [(2, 469), (38, 475)]
    witness, count = joint["earlier"](books, arms)
    assert count == 2 and witness == (60, 486)
    assert joint["check"](destination, arms, witness) == 506
    wrong = [arms[0]._replace(ordinal=470), arms[1]]
    with pytest.raises(AssertionError):
        joint["check"](destination, wrong, witness)
