"""An exact reduction to small binary systems, followed by full settlements."""

from collections import Counter
import json

from ...janus_carry.trial import neighbours
from .. import stationary
from . import paired


def span(basis):
    rows = [0]
    for v in basis:
        rows.extend([v ^ a for a in rows])
    return rows


def preimage(transform, basis, target):
    """Solve T x = target on the given binary span, keeping every free direction."""
    table, free = {}, []

    def reduce_column(y, x):
        while y and y.bit_length() in table:
            z, w = table[y.bit_length()]
            y ^= z
            x ^= w
        return y, x

    for v in basis:
        y, x = reduce_column(transform(v), v)
        if y:
            table[y.bit_length()] = y, x
        else:
            free.append(x)
    y, x = reduce_column(target, 0)
    return (None if y else x), free


def test_all_launches():
    near = neighbours(1)
    n = len(near)
    basis = [1 << i for i in range(n)]
    rows = [basis[i] | sum(basis[j] for j in contacts) for i, contacts in enumerate(near)]

    def laplace(x):
        return sum(((row & x).bit_count() & 1) << i for i, row in enumerate(rows))

    _, kernel = preimage(laplace, basis, 0)
    assert len(kernel) == 12
    viable = Counter()
    for profile in span(kernel):
        if profile in (0, (1 << n)-1):
            continue
        base, _ = preimage(laplace, basis, profile)
        assert base is not None

        def obstruction(y):
            return laplace(laplace(y & profile))

        lift, free = preimage(obstruction, kernel, obstruction(base))
        if lift is None:
            continue
        starts = sorted(base ^ lift ^ v for v in span(free))
        if profile == stationary.SHORT:
            assert tuple(starts) == paired.LAUNCHES
        for start in starts:
            # Independent contact computation including the whole memory.
            old = current = start
            memory = set()
            for _ in range(8):
                assert laplace(current) == profile
                different = {(i, j) for i, adj in enumerate(near) for j in adj
                             if i < j and ((current >> i) ^ (current >> j)) & 1}
                nxt = old
                for i, j in different - memory:
                    nxt ^= basis[i] | basis[j]
                memory ^= different
                old, current = current, nxt
            assert old == current == start and not memory
            viable[profile] += 1
    assert len(viable) == 73 and sum(viable.values()) == 496
    assert viable[stationary.SHORT] == 8


def test_paired_releases():
    data = json.loads(paired.RECORD.read_text(encoding="utf-8"))
    for arm in ("plain", "alternate"):
        assert paired.collect(arm == "alternate") == data[arm]
    assert data["plain"]["arrivals"] == [[7, 7]] * 8
    assert Counter(map(tuple, data["alternate"]["arrivals"])) == {(7, 7): 4, (9, 9): 4}
