"""Exact grant changes on the second-ring shield around observer 408."""

from collections import Counter

HOME = 408
PAYERS = (387, 397, 415)
AXES = ((1, -1, 0), (0, 1, -1), (1, 1, 1))
SIZE = 6


def potentials(near):
    assert set(near[HOME]) == set(PAYERS)
    second = {p: sorted(set(near[p]) - {HOME}) for p in PAYERS}
    outer = {v: set(near[v]) - {p} for p in PAYERS for v in second[p]}
    assert len(outer) == 6 and all(len(row) == 2 for row in outer.values())
    shares = Counter(w for row in outer.values() for w in row)
    assert sorted(shares.values()) == [1]*6 + [2]*3
    for axis in AXES[:2]:
        field = dict(zip(PAYERS, axis))
        for p in PAYERS:
            for j, v in enumerate(second[p], 1):
                field[v] = j*field[p]
                child, = [w for w in outer[v] if shares[w] == 1]
                field[child] = 3*field[v]-field[p]
        yield field
    yield dict.fromkeys({HOME, *PAYERS, *outer, *shares}, 1)


def changes(near):
    """Keys must be working registers. Missing neighbours lead to collection."""
    fields = list(potentials(near))
    shifts = []
    for field in fields:
        shift = Counter()
        for u, weight in field.items():
            assert len(near[u]) == 3 and all(v in near for v in near[u])
            shift[u] += 3*weight
            for v in near[u]:
                shift[v] -= weight
        assert sum(shift.values()) == 0
        assert all(not shift[v] for p in PAYERS for v in [p, *near[p]])
        shifts.append(shift)
    reserve = {u: SIZE*max(abs(d[u]) for d in shifts) for u in near}
    yield "base", {}, reserve
    for i, (field, shift) in enumerate(zip(fields, shifts)):
        for sign in (-1, 1):
            k = sign*SIZE
            yield f"{i}/{sign}", {u: k*w for u, w in field.items()}, {
                u: x+k*shift[u] for u, x in reserve.items()
            }
