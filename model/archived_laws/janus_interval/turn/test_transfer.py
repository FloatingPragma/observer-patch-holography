"""An exhaustive stationary count and the fixed transfer experiment."""

from collections import Counter
import json

from ...janus_carry.trial import neighbours
from .. import search
from ..test_patches import null_space
from . import transfer


def solutions(equations, n):
    pivots = {}
    for mask, bit in equations:
        while mask:
            i = mask.bit_length()-1
            if i not in pivots:
                pivots[i] = mask, bit
                break
            v, b = pivots[i]
            mask ^= v
            bit ^= b
        if not mask and bit:
            return []
    answers = [0]
    for i in range(n):
        if i not in pivots:
            answers += [x | 1 << i for x in answers]
        else:
            row, bit = pivots[i]
            answers = [x | (bit ^ ((row & x).bit_count() & 1)) << i for x in answers]
    return answers


def rates(near, x):
    return tuple(sum(((x >> i) ^ (x >> j)) & 1 for j in v) for i, v in enumerate(near))


def census(level):
    near = neighbours(level)
    rows = search.responses(near, 1)[0]
    n = len(near)
    classes, totals = Counter(), Counter()
    seen = set()
    for k in null_space(rows, n):
        equations = [(v, (k >> i) & 1) for i, v in enumerate(rows)]
        for i, contacts in enumerate(near):
            other = [j for j in contacts if ((k >> i) ^ (k >> j)) & 1]
            if other:
                assert len(other) == 2
                equations.append((sum(1 << j for j in other), 1))
        lifts = solutions(equations, n)
        totals["stable"] += len(lifts)
        for x in lifts:
            first = rates(near, x)
            assert first == rates(near, x ^ k)
            if 0 not in first:
                classes[tuple(sorted(set(first)))] += 1
                totals["active"] += 1
                seen.add(x)
    return classes, totals, seen


def test_stationary():
    small, totals, _ = census(0)
    assert totals == dict(stable=128, active=64)
    assert small == {(1,): 12, (1, 3): 52}
    large, totals, seen = census(1)
    assert totals == dict(stable=8252, active=4156)
    assert large == {(1,): 12, (1, 3): 4084, (1, 2): 60}
    assert set(transfer.OPENINGS) <= seen and transfer.CASES[-1] not in seen


def test_transfer():
    data = transfer.collect()
    assert data == json.loads(transfer.RECORD.read_text(encoding="utf-8"))
    for entry in data["findings"]:
        i, home = entry["case"], entry["home"]
        first = 1 if home == 45 else min(3, 1+i)
        late = 1 if i == 3 else first
        assert entry["counted"] == [first]*8 + [late]*2 + [first]
        assert entry["possible"][:3] == [[first], [first], [late]]
        assert first in entry["possible"][3]
        if i == 3 and home == 43:
            assert entry["misses"]["9_3"] and entry["misses"]["10_3"]
