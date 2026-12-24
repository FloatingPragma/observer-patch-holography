"""Short checks on Janus records, controls and the operator calculation."""

import json
from functools import reduce
from itertools import product
from operator import xor

from . import law
from .hierarchy import angles, operators, verify
from .hierarchy.causal_reader import HERE, inside, rank, sequence


def test_distinct_bit_completes_xor_on_three_pages():
    by_summary = {}
    for row in product(range(4), repeat=3):
        summary = reduce(xor, (inside(z, 2) for z in row))
        reading = reduce(xor, row), int(len(set(row)) == 3)
        assert by_summary.setdefault(summary, reading) == reading
    assert len(set(by_summary.values())) == len(by_summary) == 8
    oblique = json.loads((HERE / "oblique.json").read_text())
    assert (
        sorted([z, d, s] for s, (z, d) in by_summary.items())
        == oblique["net_distinct_summary"]
    )
    assert oblique["total"] == dict(a0=41600, b0=3200, a1=22400, b1=-3200)
    assert oblique["histogram_moments"][3] == [12800, 0]
    for key, mass in oblique["by_verdict_and_net"].items():
        if len(set(key[:3])) > 1:
            assert mass["a0"] == mass["a1"] and mass["b0"] == mass["b1"]
    assert json.loads((HERE / "aligned.json").read_text())["total"] == dict(
        a0=64000, b0=0
    )


def test_two_equal_parities_different_pairs_on_actual_books():
    case = json.loads((HERE / "oblique.json").read_text())
    example = case["example"]
    others = law.opening(20, case["seed"])[1:]
    for poles, types in zip(example["poles"], example["types"], strict=True):
        start = ((0, tuple(zip(case["requests"], poles, strict=True))),) + others
        _, books, _, clocks = law.run(0, start, order=2)
        assert clocks[19][-1] == 9
        reports = books[19][-1][0][0]
        assert [2 * int(r.x < 0) + int(r.y < 0) for r in reports] == types
        assert "".join("+" if r.w == 1 else "-" for r in reports) == example["verdicts"]
        assert reduce(xor, types) == example["net"]
    assert [len(set(row)) for row in example["types"]] == [2, 3]


def test_measured_angles():
    angles.check()


def test_membership_rank_and_inclusive_order():
    for d in (2, 3, 7):
        assert rank(inside(z, d) for z in range(1 << d)) == (1 << d) - 1
    rows = sequence([1, 2, 3], [(0,), (0, 1), (0, 1, 2)])
    assert rows[1] == [5, 3, 7]
    assert [rank(v) for v in rows] == [2, 3, 3, 3, 3]


def test_verdict_bound_and_mixed_encoding():
    record = json.loads((HERE / "operators.json").read_text())
    assert json.loads(json.dumps(operators.enumerate_lifts())) == record
    assert record["recoding"]["permutations_six_targets_rank_five"] == 4


def test_independent_record_reading():
    verify.main()


def test_rank_on_two_individual_pasts():
    from .hierarchy import pasts

    result = pasts.compare()
    assert result == json.loads((HERE / "pasts.json").read_text())
    assert [case["rank_R3"] for case in result["checks"]] == [127, 124]
