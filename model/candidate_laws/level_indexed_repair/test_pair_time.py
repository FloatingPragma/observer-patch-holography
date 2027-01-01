"""Cross-prediction of readings, and independent checks of the clock obstruction."""

from collections import Counter
import gzip
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

import pytest


HERE = Path(__file__).parent / "experiments" / "collective_current" / "two_remaining"
C = run_path(str(HERE / "same_clock.py"))
P = C["P"]


def test_reports_and_propagation():
    for name, digest in (
        ("pair_time", "bd74cb5bb187de2ac07a498e195c595843f001c8d90782dc63fbe28a9be4fe0e"),
        ("nearby", "4cae0a0809e15f2ce18031dd9903447d5686c5efcf827af68cc1982a9eee1f1a"),
        ("same_six", "ba764c5c8577e87f039e2062048fa0a32ff073d8b1a2635e3f3c0b41f29ba3d9"),
    ):
        assert sha256(gzip.decompress((HERE / (name + ".json.gz")).read_bytes())).hexdigest() == digest
    assert C["complete"]()[74831] == {
        "requests": 3056, "fixed": 1528, "miss_if_first": 1371, "single": 2820,
        "clean": 2446, "split": 1223, "multiple": 234, "bypass": 42, "two": 32, "unanswered": 2,
    }
    default, reverse = P["summary"](P["prefixes"]())
    assert default["requests"] == default["fixed"] == 1521
    assert default["split"] == 1188 and default["unanswered"] == 12
    assert reverse["requests"] == 765 and reverse["miss_if_first"] == 729
    assert reverse["clean"] == 590 and reverse["unanswered"] == 6


def test_predict_without_the_response_and_reject_a_wrong_rank():
    rows = C["load"]("pair_time")
    _, _, _, _, pair, _ = rows[-2]
    a, b = map(P["Reader"], pair)
    # End the local book at the issue. No reply or responder journal available.
    k = a.sent[823]
    door, slot, raw, stamps = pair[0]
    reader = P["Reader"]([door, slot, raw[:2*(k+1)], stamps[:a.credit[k]]])
    assert list(P["forecasts"](reader, 0))[-1] == (823, 826, 4941, 4941)
    assert b.time(b.received[823]) == 4941
    end = a.received[826]
    assert b.time(b.sent[826]) == 4945
    assert a.time(end) == 4946
    assert 4945 in P["reply"](a, k, end)
    assert a.credit[k] + a.mark(end) == 4943
    x, y = map(P["Reader"], rows[-1][4])
    y.slot = 0
    with pytest.raises(AssertionError):
        P["measure"](x, y)


def test_equal_pair_readings_can_hide_a_second_dispatch():
    reader = run_path(str(HERE / "dispatch.py"))
    raw = gzip.decompress(reader["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == "9d75ae037951f81cc529b7e1600d7ff1b62ebf19b05aeb1100fc284f29516be7"
    rows = C["load"]("dispatch")
    reader["check"](rows)
    # A single altered incoming mark breaks the indistinguishable prefix.
    rows[1][0][0][3][100] -= 1
    with pytest.raises(AssertionError):
        reader["check"](rows)


def test_same_ticket_numbers_and_alternative_weights():
    results = dict(C["reserved"]())
    assert len(results) == 16
    assert Counter(val for (_, s, _), val in results.items() if s != 1477) == {
        (True, True, True): 2, (False, True, True): 9, (False, True, False): 1,
    }
    assert results[2, 93314, True] == (False, True, False)
    first = C["load"]("same_six")[0]
    assert first[-1] == [
        [[6, 15, 21], [4, 16, 22]], [[110, 428, 661], [118, 464, 666]],
        [[463, 1841, 2586], [407, 1615, 2587]],
    ]
    # No mark is learned before its owner's very first issue.
    charts = first[4][1][3]
    charts[0][0] = 4
    with pytest.raises(AssertionError):
        C["local"](first[4][1][2], charts, 1)


@pytest.mark.skipif(sys.platform != "linux", reason="Native C11 replay on Linux")
def test_full_sphere_changing_the_reader():
    from . import Settlement, prepare

    native = run_path(str(HERE / "pair_acquire.py"))
    n = run_path(str(HERE / "nearby.py"))
    assert next(native["acquire"](prepare, Settlement)) == C["load"]("pair_time")[0]
    assert next(n["acquire"](prepare, Settlement)) == C["load"]("nearby")[0]
    assert next(n["reserved"](prepare, Settlement)) == C["load"]("same_six")[0]
