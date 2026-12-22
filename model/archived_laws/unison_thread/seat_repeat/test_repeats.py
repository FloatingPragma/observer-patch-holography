"""Independent reconstruction from slot adjacency and discarded-branch controls."""

from collections import Counter
import json

import numpy as np
import pytest

from model.candidate_laws.unison_thread.seat_repeat import read
from model.candidate_laws.unison_thread.seat_stock import observed


@pytest.mark.parametrize("key", list(observed.PINS))
def test_from_ballot(key):
    data = observed.load(key)
    w, lab = data["words"], data["lab"]
    got = {row[:5]: row[5:] for row in read.decode(data)}
    expected = {}
    for h, p in enumerate(lab[0, :, 1].tolist()):
        times = np.flatnonzero((lab[:, h, 1] == p) & (lab[:, p, 1] == h))
        for t in times:
            k, i = lab[t, h, [0, 2]].tolist()
            j = int(lab[t, p, 2])
            if lab[t, i, 2] != h or lab[t, j, 2] != p or k in (h, i, p, j):
                continue
            q = int(w[t, h, 1] // 27 + w[t, p, 1] // 27) - 2
            if abs(q) != 1 or w[t, i, 2] // 27 != 1 or w[t, j, 2] // 27 != 1:
                continue
            v = w[t, :, 2] // 3 % 3
            if v[k] != 1 or not (v == 0).any() or not (v == 2).any():
                continue
            chart = (h, i, p, j)
            (seat,) = [c for c in chart if v[c] == 1 + q]
            first = h if w[t, h, 1] // 27 != 1 else p
            expected[t + 1, *chart] = (q, first, seat, j if seat == p else seat)
            # Force the three tested outcomes and the next labelling out of view.
            # Earlier writes aren't needed apart from the ballot.
            masked = np.stack([w[0], w[t]])
            masked[1, [h, p], 1:] = 255
            masked[1, [i, j], 2] = 255
            slots = np.stack([lab[0], lab[t]])
            assert read.certified(masked, slots, (1, *chart))
    assert expected == got
    report = json.loads((read.receipts.HERE / "results.json").read_bytes())[key]
    assert len(got) == report["reports"]
    assert max(Counter(x[1] for x in got).values()) == report["most_at_one_home"]


def test_two_receivers():
    x = read.paired()
    assert [s["seal"] for s in x["seals"]] == [4562, 4562]
    assert x["labels"][0] == 77 and x["labels"][-1] == 4514
    assert np.diff(x["labels"]).min() >= 2
    assert x["frozen_errors"] == [16, 10]
    assert x["local_candidates"] == [62, 63]
    assert x["minimum_gap"] == pytest.approx(0.007547664724125602)
    assert Counter(x["seat"]) == {201: 10, 206: 12, 262: 16, 268: 12}
    assert Counter(x["q"]) == {1: 49, -1: 1}
    assert Counter(x["entry"]) == {201: 22, 262: 28}
    for s, q, origin, lo, hi in zip(
        x["seat"], x["q"], x["entry"], x["lo"], x["hi"], strict=True
    ):
        edge = [int((a > b) == (q > 0)) for a, b in zip(lo, hi, strict=True)]
        assert s == (
            (201 if edge[1] else 206) if edge[0] else (262 if edge[2] else 268)
        )
    # Check every possible setting, with either centre occupied initially.
    for sign in (-1, 1):
        for start in (1, 1 + sign):
            for outcome in range(4):
                h = 1 + sign if outcome < 2 else 1
                p = 2 + sign - h
                left, right = (1 + sign, 1) if outcome == 0 else (1, h)
                x1 = 27 * start + 9 * (2 + sign - start) + 3 * h + p
                x2 = 27 * h + 9 + 3 * left + right
                for middle in [0, 1] if outcome == 2 else [2]:
                    assert read.predict((0, 1, 2, 3), [x1, x2], middle) == outcome
