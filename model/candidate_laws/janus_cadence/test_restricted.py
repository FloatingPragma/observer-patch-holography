"""Check the launch restriction, including constructive positive controls."""

import json
from pathlib import Path

from . import overlap, readings, restricted, trial


def test_shifted_phases():
    for k in (1, 2):
        for start in ((1, 0), (0, 1), (1, 1)):
            cycle = [p for p, _ in readings.predict(start, (0, 0), k, 5*k)]
            for i, (a, b) in enumerate(cycle):
                left, right = cycle[i-2], cycle[(i+2) % len(cycle)]
                total = (left[0] ^ right[0], left[1] ^ right[1])
                assert total == ((a ^ b, a) if k == 1 else (b, a ^ b))


def test_restricted_launches():
    assert set(restricted.CENTRES) == set(overlap.atlas()[2])
    groups = restricted.supports()
    assert sum(map(len, groups.values())) == 1 << 16
    assignments = restricted.candidates(groups)
    assert len(assignments) == 1292
    assert len(assignments[0]) == len(assignments[restricted.ALL]) == 2043
    mixed = {s: ps for s, ps in assignments.items() if s not in (0, restricted.ALL)}
    assert min(s.bit_count() for s in mixed) == 4
    assert max(map(len, mixed.values())) == 99

    openings, choices = restricted.anchored()
    assert len(choices) == 340 and sum(map(len, choices.values())) == 7920
    assert len(set(openings)) == 16
    for u in openings:
        # A simultaneous reversal preserves every contact comparison.
        assert u ^ ((1 << 80) - 1) in openings
        if u & 1:
            continue
        assert not list(restricted.survivors(u, choices, 7))
        check_rows(u)
    six = set(restricted.survivors(trial.A, choices, 6))
    assert len(six) == 920
    p = sum(((m & restricted.LAUNCH).bit_count() % 2) << j
            for j, m in enumerate(restricted.readers()))
    assert (303, p) in six


def check_rows(opening):
    # Propagate source impulses forward and read the actual pair at each patch.
    near = readings.neighbours(1)
    errors = restricted.errors(opening, 7)
    for i in range(80):
        columns = readings.forecast(near, opening, 1 << i, 7)
        for j, h in enumerate(restricted.CENTRES):
            pair = readings.masks(h)[:2]
            actual = [readings.project(c, pair) for c in columns]
            for k in (1, 2):
                predicted = readings.predict(actual[0], (0, 0), k, 7)
                for t, (want, _) in enumerate(predicted):
                    if t:
                        for b in (0, 1):
                            v = errors[2*j+b][k-1][t-1]
                            assert (v >> i & 1) == actual[t][b] ^ want[b]


def test_correlated_release():
    results = restricted.collect()
    assert results == json.loads(Path(restricted.__file__).with_suffix(".json").read_text())
    scores = results["scores"]
    assert {h for h, (k, _) in scores["A"].items() if k == 2} == {
        "0", "1", "2", "5", "13", "33"
    }
    assert {h for h, (_, t) in scores["A"].items() if t == 6} == {
        "1", "2", "10", "13", "21", "26", "33"
    }
    assert {h for h, (_, t) in scores["A"].items() if t is None} == {"0", "58"}
    assert all(t is None or t >= 6 for _, t in scores["A"].values())
    assert {h for h, (k, _) in scores["B"].items() if k is None} == {"2", "26", "49"}
    assert all(pair == [1, None] for pair in scores["plain"].values())
