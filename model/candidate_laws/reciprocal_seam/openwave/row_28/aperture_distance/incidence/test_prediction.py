"""Replay, independent minimum separation and a failing identification control."""

from fractions import Fraction as F
from itertools import combinations
import json

import pytest

from . import read as m


def test_record():
    record = json.loads((m.HERE / "record.json").read_bytes())
    assert m.record() == record
    assert (record["predicted_116_at_15"], record["observed_116_at_15"]) == (5, 2)
    trial, reverse = record["trials"]
    for a, b, p in zip(
        trial["observed_at_15"],
        reverse["observed_at_15"],
        record["parking_at_15"],
        strict=True,
    ):
        assert all(F(x) + F(y) == 2 * F(z) for x, y, z in zip(a, b, p, strict=True))


def test_missing_premise():
    common = (4,) * 4
    order = (3, 4, 5, 6)
    assert m.predict(common, common, common, 5, order, [7] * 3) == 7
    for k, other in enumerate(
        ([4, 4, 4, 3], [4, 3, 4, 4], [3, 4, 4, 4], 4, (3, 4, 5, 5), (5, 6, 5))
    ):
        args = [common, common, common, 5, order, [5] * 3]
        args[k] = other
        with pytest.raises(ValueError):
            m.predict(*args)


def test_raw_gap_and_worst_case_tail():
    data = json.loads((m.HERE / "record.json").read_bytes())["two_reports"]
    early, tail = [tuple(map(F, data[k])) for k in ("early", "tail")]
    late = [tuple(map(F, row)) for row in data["late"]]
    raw = []
    eps = F(data["per_difference_error"])
    for word in m.WORDS:
        x, *rest = word
        a = tuple(x * y for y in early)
        b = tuple(x * z + y for z, y in zip(tail, m.f.code(late, rest), strict=True))
        raw.append(a + b)
        for e in [-eps, eps]:
            pair = tuple(y + e for y in a), tuple(y + e for y in b)
            # Independently corrupted calibration. Errors add at the second read.
            assert m.decode(pair, early, tuple(y - x * e for y in tail), late) == word
    gap = min(m.norm(m.delta(a, b)) for a, b in combinations(raw, 2))
    assert gap == F(data["raw_minimum_gap"]) == F(1, 9447840)
    # A midpoint between words with x=1 and differing second symbol lies
    # in both subtraction error balls exactly when 4 epsilon = gap.
    tie = tuple(y + z / 2 for y, z in zip(tail, late[0], strict=True))
    with pytest.raises(ValueError):
        m.decode((early, tie), early, tail, late, gap / 4)
