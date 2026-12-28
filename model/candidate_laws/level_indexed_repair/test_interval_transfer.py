"""Cross-check the receipt comparison and the two unresolved releases."""

from collections import defaultdict
import json

import pytest

from .experiments.collective_current.flight_clocks.interval_transfer import (
    check,
    comparison,
    predict,
)
from .experiments.collective_current.flight_clocks.interval_transfer.partners import (
    read as partners,
)


def test_replay_hiding_the_receiving_book():
    result = check.report()
    assert result == predict.load("readings.json")
    assert result["original"]["3483-3483"] == [[38, 38], [1144, 1144]]
    assert result["original"]["3483-cleared"] == [[30, 30], [74, 74]]
    for key, n, matched in (("first", 606, 594), ("followup", 576, 558)):
        row = result[key]["counts"]["new"]
        assert (row["pairs"], row["cut"]) == (n, matched)


def test_actual_two_way_ambiguity():
    data = predict.load("trials.json.gz")
    trials = data["trials"] + predict.load("followup.json.gz")
    twins = predict.load("twins.json")
    assert len(twins) == 12
    admitted, _ = comparison.calibrate(data["early"])
    for item in twins:
        a, b = item["controls"]
        assert a[:2] == b[:2] and item["bits"] == [[0, 1], [1, 1], [0, 0]]
        row = next(t for t in trials if t["control"] == b)
        wide, exact = item["tapes"]
        assert row["words"]["34"] == exact
        assert item["outside"] == check.digest(
            {i: w for i, w in row["words"].items() if i != "34"}
        )
        for words in [wide, exact]:
            receipts = check.reference(data, {"words": {"34": words}}, "34")
            assert (receipts[53, 1, 642] < receipts[57, 1, 645]) == (words == wide)
        if b[1] == 51:
            public = dict(row["words"])
            for words, expected in [(wide, (142, 148)), (exact, (74, 74))]:
                public["34"] = words
                panel = comparison.Panel(data["early"], public, data["sent"])
                time = comparison.Comparison(panel, admitted)
                assert time.interval((72, 7), (72, 10)) == comparison.Span(*expected)
                if words == wide:
                    assert time.interval((201, 1), (72, 10)) == comparison.Span(
                        177, 177
                    )
                    assert time.interval((207, 1), (72, 10)) == comparison.Span(
                        175, 175
                    )


def test_same_intake_and_strict_bounds():
    assert comparison.Span(0, 0).sign() == 0
    assert comparison.Span(0, None).sign() == 1
    assert comparison.Span(None, 0).sign() == -1
    assert comparison.Span(-2, 3).sign() is None
    graph = defaultdict(list)
    for i, j in [(0, 1), (1, 2), (2, 0)]:
        comparison.join(graph, i, j, 1)
    with pytest.raises(ValueError, match="Inconsistent closed path"):
        comparison.connected(graph, 0)


def test_no_hidden_tape_and_no_mismatched_label():
    data = predict.load("trials.json.gz")
    row = data["trials"][0]["words"].copy()
    with pytest.raises(AssertionError):
        predict.estimate(data["early"], data["sent"], set(), row, 34)
    raw = bytearray.fromhex(row["34"])
    raw[0] ^= 8
    row["34"] = raw.hex()
    with pytest.raises(AssertionError):
        comparison.Panel(data["early"], row, data["sent"])


def test_bounds_distinguish_ties_from_impossible_cycles():
    # Three unconstrained intake dates. A zero cycle forces equality
    # for weak bounds and is impossible for strict ones.
    from types import SimpleNamespace

    graph = comparison.Comparison(
        SimpleNamespace(counts={0: 1, 1: 1, 2: 1}, matches={}), set()
    )
    path = {(0, 1): 3, (1, 2): -1}
    assert graph.close(path, strict=True)
    assert graph.minimum(path, (0, 1), (2, 1)) == 2
    assert graph.minimum(path, (2, 1), (0, 1)) is None
    for strict in (False, True):
        for back in [-3, -2, -1]:
            edges = {**path, (2, 0): back}
            assert graph.close(edges, strict=strict) == (
                back < -2 or (back == -2 and not strict)
            )
    with pytest.raises(ValueError, match="Invalid operation"):
        comparison.Panel({"0": {"near": []}}, {"0": "07"})


def test_partner_marks_and_integer_certificates():
    data = partners.read()
    weights = json.loads((partners.HERE / "weights.json").read_bytes())
    partners.verify(data, weights)
    for seed, count, minimum in [("1477", 22, 1502), ("3003", 14, 332)]:
        books = data["chains"][seed]["books"]
        steps = weights[seed]
        assert len(steps) == count
        assert min(map(min, partners.certificate(books, steps).values())) == minimum
        with pytest.raises(ValueError, match="contradiction"):
            partners.certificate(books, steps[1:])
    first = next(iter(data["stars"].values()))
    arm = next(iter(first["arms"].values()))
    arm["marks"][0][0] = 10**6
    with pytest.raises(AssertionError):
        partners.score(data["stars"])
