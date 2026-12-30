"""Audit the local reading, the paid witnesses and the complete-sphere transfer."""

from collections import Counter
import gzip
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

import numpy as np
import pytest

from .opening import prepare


ROOT = Path(__file__).parent / "experiments" / "particle_identification" / "propagation" / "paid_returns"


@pytest.fixture(scope="module")
def whole():
    before = sys.path.copy()
    try:
        yield run_path(str(ROOT / "whole.py"))
    finally:
        sys.path[:] = before


def raw(module, digest):
    data = gzip.decompress(module["ARCHIVE"].read_bytes())
    assert sha256(data).hexdigest() == digest
    return data


def test_source_trials(whole):
    reader = whole["proof"]["reader"]
    runs = reader["runs"]
    data = raw(runs, "8f25269b573aba4a7a6339952ca898db9a2315ba17bbe5646b23affa14545a3a")
    totals, _ = reader["check"](data)
    assert Counter(totals.values()) == {8: 8, 6: 6, 5: 4}
    # The source changes its first two-job payment after whole turns.
    for (s, skip, _, _), a, books in runs["unpack"](data):
        op = np.frombuffer(books[s], dtype=np.uint8) & 7
        out = op < 3
        breaks = np.r_[0, np.flatnonzero(out[:-1] != out[1:]) + 1, len(op)]
        for lo, hi in zip(breaks[:-1], breaks[1:], strict=True):
            if out[lo] and (hi - lo) % 3:
                assert hi - lo == 2
                assert skip not in a.near[s, op[lo:hi]]
                break
        else:
            pytest.fail("No two-job burst at the source")


def test_a_missing_original_breaks_the_comparison(whole):
    reader = whole["proof"]["reader"]
    runs = reader["runs"]
    data = gzip.decompress(runs["ARCHIVE"].read_bytes())
    (s, _, _, _), a, books = next(runs["unpack"](data))
    path, credits, _ = runs["ROUTES"][s]
    reader["measure"](a, books, path, credits)
    # Damage a carried mark on an outward issue without changing its direction.
    altered = bytearray(books[path[0]])
    altered[2 * credits[0]] ^= 8
    books[path[0]] = bytes(altered)
    with pytest.raises(AssertionError):
        reader["measure"](a, books, path, credits)


def test_reflection_and_absorption(whole):
    test = whole["proof"]["test"]
    branch = test["runs"]
    data = raw(branch, "923f0afd3434e9b56231790317a568aeef3cf2a834913e2ada58c3341c059b23")
    reports, _ = test["check"](data)
    assert len(reports) == 42
    early, late, full = (" ".join([s] * 6) for s in ("2", "32", "33"))
    for name in branch["CASES"]:
        for reverse in (False, True):
            assert reports[name, 7108, reverse][0] == early
            assert reports[name, 7122, reverse][0] == full
            assert reports[name, 7134, reverse] == {
                "original": (late, 3), "other": (full, 3), "turn": (full, 2),
                "spare": (full, 0), "away": (full, 0), "return": (late, 0),
                "through": ("33 32 32 32 32 32", 0),
            }[name]


def test_complement_of_three_cyclic_jobs():
    for hand in range(3):
        for spare in range(4):
            for deficit in range(4):
                stock = 1 + spare + (3 - deficit)
                ready = hand
                paid = []
                while stock > 1 and len(paid) < 3:
                    paid.append(ready)
                    ready = (ready + 1) % 3
                    stock -= 1
                remaining = max(0, deficit - spare)
                assert set(range(3)) - set(paid) == {
                    (hand - 1 - i) % 3 for i in range(remaining)
                }
                assert ready == (hand - remaining) % 3
                assert stock - 1 == max(0, spare - deficit)
                assert remaining + spare - (stock - 1) == deficit


def test_level_202_contacts(whole):
    proof = whole["proof"]
    near, back = proof["tile"]()
    # Independently address the whole Level 202 sphere and check each side.
    chart = run_path(str(ROOT.parents[1] / "energy" / "recoil" / "sphere.py"))
    n = len(near)
    for h in range(n):
        actual = chart["chart"](2 * h)
        assert not any(v % 2 == 0 for v in actual)
        assert tuple(min(v // 2, n) for v in actual) == tuple(np.minimum(near[h], n))
        assert chart["drain"](h) == (h % 257 == 139)
    h, k = np.where(near < n)
    assert (near[near[h, k], back[h, k]] == h).all()
    # Protected addresses on the smaller complete levels remove no collector.
    levels = run_path(str(ROOT.parents[1] / "duration" / "levels.py"))
    levels["protected"]()


def test_unknown_directions_and_cut_inputs(whole):
    proof = whole["proof"]
    completed = Counter()
    for key, a, use in proof["cases"]():
        result = proof["enclose"](a, use)
        assert result is not None
        completed[result] += 1
        if key[:2] == ("original", 7134):
            assert proof["enclose"](a, use, radius=0) is None
            assert proof["enclose"](a, use, limit=120) is None
    assert completed == {(286, 349): 3, (125, 335): 2, (286, 400): 7, (288, 400): 14}


def test_complete_opening_matches_smaller_reference(whole):
    for level in range(2, 6):
        a = prepare(level, seed=32001)
        b = whole["complete"](level, 32001)
        for key in vars(a):
            assert np.array_equal(getattr(a, key), getattr(b, key))
    full = whole["complete"](6, 32001)
    assert len(full.names) == 81920 and full.names == list(range(81920))
    assert not any(h // 2 % 257 == 139 for h in full.sources)


def test_complete_level_six_words(whole):
    data = raw(whole, "d6cc26e9685d225d12b9b28ead062eb4cc28221acd68e1bf3f9ce4bbc13be081")
    assert whole["compare"](data) == {
        ("original", 7108): ("2 2 2 2 2 2", 3),
        ("original", 7122): ("33 33 33 33 33 33", 3),
        ("original", 7134): ("32 32 32 32 32 32", 3),
        ("through", 7134): ("33 32 32 32 32 32", 0),
        ("spare", 7134): ("33 33 33 33 33 33", 0),
    }


def test_free_source_on_fresh_complete_spheres(whole):
    trial = run_path(str(ROOT / "blind.py"))
    data = raw(trial, "cc0e6a018caf748fb2e8f8b6dd971abad3247ceba4e71172ce7c5cf15abc9e49")
    assert trial["compare"](data) == {71107: ("32", 2), 71108: ("33", 0), 71109: ("32", 2)}
    free = np.ones(2 * 20 * 4**6 + 1, bool)
    free[list(trial["FRAME"])] = False
    assert free[7133] and sum(~free) == 202
    for seed in trial["SEEDS"]:
        a = trial["opening"](seed)
        assert np.array_equal(a.hand[free], np.random.default_rng(seed).integers(
            3, size=len(free), dtype=np.int32)[free])


def test_reduced_conditions_and_opportunities(whole):
    check = run_path(str(ROOT / "packing.py"))
    assert check["verify"]() == {
        (skip, reverse): (code,) * 6
        for skip, code in ((7108, "2"), (7122, "33"), (7134, "32"))
        for reverse in (False, True)
    }
    assert check["groups"](168) == 0 and check["groups"](169) >= 1
    assert check["groups"](202) == 109456224671761589430
    assert check["groups"](202, 7, 25) == 46551
    assert check["groups"](202) == check["opportunities"](202) // 3**203
    branch = check["routes"]
    a = branch["opening"]("original", 7134, False)
    use = {u: 855 for u in branch["sites"](a) if u != 7122}
    with pytest.raises(AssertionError):
        check["predict"](a, use, fixed=list(use))


def test_agreement_can_be_wrong(whole):
    late = run_path(str(ROOT / "late.py"))
    routes = late["routes"]
    original = gzip.decompress(routes["ARCHIVE"].read_bytes())
    all_books = {case: books for case, _, books in routes["unpack"](original)}
    for reverse in (False, True):
        x = all_books["original", 7122, reverse]
        y = all_books["turn", 7134, reverse]
        assert x[7133][0:6] != y[7133][0:6]
        for u, c in zip(routes["PATH"], routes["CREDITS"], strict=True):
            end = 2 * c + 3 + 12
            assert x[u][:end] == y[u][:end]
            assert whole["proof"]["test"]["local"](x[u][:end], c) == "33"
    data = raw(late, "75a57cf8b475dcc7885915f017ef4c00cb96401ab6905900dfe1cee9ba3e848a")
    assert late["compare"](data) == [
        (((0, 1, 1), 7134, reverse), u, 0, 2)
        for reverse in (False, True) for u in (6945, 2752, 2759)
    ]


def test_all_opening_settings(whole):
    study = run_path(str(ROOT / "witness.py"))
    counts, misses = study["certify"]()
    assert counts == {0: 36, 1: 36, 2: 36}
    assert misses == [((0, 1, 1), 7134, 2, (0, 0, 0), (2, 2, 2))]


def test_disjoint_reports_and_local_ties(whole):
    study = run_path(str(ROOT / "witness.py"))
    data = raw(study, "a8bc5274951f9f366ec3c03955c3875588dd58698c7de871b6bc02ac738ffc10")
    results, books = study["compare"](data)
    assert results == {
        (seed, skip): (actual, (actual,) * 3)
        for seed in (92178, 92179)
        for skip, actual in ((7108, 1), (7122, 0), (7134, 2))
    }
    # Even access to every earlier stored word cannot separate these pairs.
    one, zero, two = (books[92178, v] for v in (7108, 7122, 7134))
    assert zero[2752] == two[2752]
    assert zero[2759][:858] == two[2759][:858]
    assert one[7106][:899] == zero[7106][:899]
    assert one[7106][899] != zero[7106][899]
    assert zero[2759][858] != two[2759][858]
    assert zero[6945][:844] == two[6945][:844]
    assert zero[6945][844] != two[6945][844]
    for skip in (7108, 7122, 7134):
        assert books[92179, skip][7106] == books[92179, 7108][7106]
    for b in (zero, two):
        assert study["late"]["decode"](b[2752], 415) == 0
    assert study["report"](zero[6945], 420) == {0, 2}
    assert study["report"](two[6945], 420) == {0, 1}
    # Give the reader the wrong witness, keeping its entire own book.
    assert study["paired"](two[2752], 415, zero[7106]) == 0
    assert study["paired"](zero[2752], 415, two[7106]) == 2
    # The paired contact audit catches a false fourth payer.
    wrong = dict(two)
    wrong[6945] = zero[6945]
    with pytest.raises(AssertionError):
        study["confirm"](study["prepare"](92178, 7134), wrong)


def test_the_cut_can_supply_both_inputs(whole):
    study = run_path(str(ROOT / "joint.py"))
    data = raw(study, "1a65f7e09a184f3197d99511566e9973c45e433a02cb8d8c2b3b04f0b4dcaae5")
    counts, misses, unresolved = study["compare"](data)
    assert counts == {(False, (2, 2)): 324, (True, (3, 3)): 5}
    assert unresolved == {5374: 81, 1070: 81}
    assert misses == [
        ((5374, x, y, 1, stock, False, True), (3, 3, 3))
        for x, y, stock in ((0, 2, 1), (2, 0, 1), (2, 2, 1), (2, 2, 4))
    ]


def test_two_inputs_at_real_collectors(whole):
    study = run_path(str(ROOT / "hexagon.py"))
    data = raw(study, "16849785eba3a24681481d81a7d2f7f7a5fcdb758aeb490f748dda4a93f9ee1b")
    results = study["compare"](data)
    assert len(results) == 7
    assert all(result == study["forecast"](d) for d, result in results.items())
    assert list(results.values()) == [
        ({5497, 5429}, 2, 2), ({5497}, 3, 3), ({5429}, 3, 3), (set(), 3, 3),
        ({5497, 5429}, 2, 3), ({6921, 2801}, 2, 2), ({6921, 2801}, 2, 3),
    ]
    counts, misses = study["certify"]()
    assert not misses
    assert counts == {
        (v, w, f): n for v in (5474, 2704)
        for w, f, n in ((3, 3, 1350), (2, 2, 54), (2, 3, 54))
    }


def test_ordinary_opening_without_direction_overrides(whole):
    study = run_path(str(ROOT / "ordinary.py"))
    data = raw(study, "3387d9465e8c0275152ba7f3ade94896f81a7d0e64010f96c5979992d7f65654")
    assert study["compare"](data) == (100354, 701162982, ({5497, 5429}, 2, 3))
    blocks = study["hexagon"]["proof"]["opportunities"]
    assert blocks(12) < 3**6 <= blocks(13)
    assert blocks(202) // 3**6 > 10**114


def test_absorbing_edge_with_all_inner_settings_matched(whole):
    study = run_path(str(ROOT / "edge.py"))
    data = raw(study, "021954d7ed7e5940a17ee7509c57b2c5ac6175113b58c04ce2f9a65bb556ad70")
    expected = [(3, 3, 3), (2, 3, 3), (2, 3, 3), (1, 2, 2), (1, 2, 3)]
    assert study["compare"](data) == [
        (((3, 3, 3), (3, 3)), (report, (2, 2))) for report in expected
    ]
