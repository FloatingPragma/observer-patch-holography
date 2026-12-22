"""Local returns, source selection and third-write causal paths."""

import json
import numpy as np

from ...unison_reply import packet, front
from ..echo.test_echo import compare
from . import read, runs, repeat


def test_read():
    result = read.report()
    compare(result, json.loads((runs.HERE / "read.json").read_bytes()))
    assert sum(z["writes"] for z in result.values()) == 8992
    assert not any(z["failures"] for z in result.values())
    for p, count, false in (("fixed", 2, 14), ("random", 1, 24)):
        obs = result["initial"]["panels"][p]
        assert obs["paired"]["request"]["plus"] == count
        assert obs["paired"]["answer"]["balanced_accuracy"] == 0.5
        assert obs["arms"]["1-0"]["vacant_at_1"] == false
    for label, expected in (("followup", (8, 0, 8)), ("repeat", (7, 1, 6))):
        hit = result[label]["starts"]["fixed-38"]
        assert (hit["mid"], hit["blocked"], len(hit["arrivals"])) == expected


def descendants(lab):
    # Partial order only. No comparison between disjoint appointments.
    nxt = {}
    for a, row in enumerate(lab):
        edges = [tuple(sorted((a, int(b)))) for b in row]
        for e, f in zip(edges, edges[1:]):
            nxt.setdefault(e, set()).add(f)
    stack = [(11, 12)]
    seen = set()
    while stack:
        e = stack.pop()
        assert e not in nxt.get(e, ())
        seen.add(e)
        stack.extend(nxt.get(e, set()) - seen)
    return sorted(e for e in seen if 1 in e)


def test_reachability_and_cancellation():
    with np.load(runs.DATA, allow_pickle=False) as f:
        for p, n in read.fresh.STARTS:
            _, t, _ = packet.unpack(f, f"{p}-{n}-1-1")
            expected = [(1, 2), (1, 5)] if (p, n) == ("fixed", 38) else []
            assert descendants(t["lab"][2]) == expected
    with np.load(repeat.DATA, allow_pickle=False) as f:
        for b, codes in enumerate(([40, 40, 50], [40, 28, 22])):
            i, t, _ = packet.unpack(f, f"fixed-38-179-{b}")
            np.testing.assert_array_equal(front._words(i)[2, 1], codes)
            assert read.predicate(t) == (1, 1)
            for e in (14, 19, 21, 8, 27, 3, 2, 6):
                trial = {k: t[k].copy() for k in ("lo", "hi")}
                trial["lo"][2, e], trial["hi"][2, e] = (
                    trial["hi"][2, e],
                    trial["lo"][2, e],
                )
                assert read.predicate(trial) == (
                    (0, 1) if e in (14, 19, 21, 8) else (1, 0)
                )


def test_one_word_only():
    words = np.full((3, 20, 3), -1)
    words[2, 1, -1] = 10
    assert read.decision(words, 3, 1) == 1
    assert read.decision(words[:2], 3, 1) == 0
    words[2, 1, -1] = 40
    assert read.decision(words, 3, 1) == 0
