"""An independent check of the memory and the two local clock selections."""

from itertools import product

from . import design, law, readings, trial


def test_minimum_memory():
    # A slow input d0,d1 followed by two agreements must reveal d1,d0.
    # All four histories are therefore distinguishable after two inputs.
    outputs = {}
    for pair in product((False, True), repeat=2):
        state = (False, False)
        result = []
        for d in (*pair, False, False):
            bit, state = law.contact(state, d)
            result.append(bit)
        assert tuple(result) == (False, pair[0], pair[1], pair[0])
        outputs[pair] = tuple(result[-2:])
    assert len(set(outputs.values())) == 4
    states = [None, *product((False, True), repeat=2)]
    for d in (False, True):
        assert {law.contact(s, d)[1] for s in states} == set(states)
        assert law.contact(None, d) == (d, None)


def test_periods_and_identification():
    for a, b, c, d in product((0, 1), repeat=4):
        for repeat in (1, 2):
            seq = list(readings.predict((a, b), (c, d), repeat, 41))
            assert readings.rate(seq[0][0], seq[1][0]) == (repeat if a or b else None)
            for k, expected in enumerate((5 if a or b else None, 4 if d else None)):
                series = [pair[k] for pair in seq]
                period = next(p for p in range(1, 11) if series[p:] == series[:-p])
                assert period == (repeat * expected if expected else 1)
    assert readings.rate((1, 1), (0, 0)) is None


def gradient(near, v, mark=None):
    """Sum over directed neighbours instead of toggling undirected edges."""
    def bit(x, i):
        return x >> i & 1

    total = 0
    for i, row in enumerate(near):
        for j in row:
            if mark is None or bit(mark, i) != bit(mark, j):
                total ^= (bit(v, i) ^ bit(v, j)) << i
    return total


def test_local_modes_and_preparation_cost():
    near = readings.neighbours(1)
    slow, fast = readings.masks(0), readings.masks(58)
    for v, lv, w, lw in (slow, fast):
        assert (gradient(near, v), gradient(near, lv)) == (lv, v ^ lv)
        assert (gradient(near, w), gradient(near, lw)) == (lw, 0)
    assert not list(readings.dependencies(enumerate(slow + fast)))
    assert not (slow[-1] & fast[-1])
    assert len(design.solve(slow, ())[1]) == 42
    solutions = design.openings(slow, fast)
    assert len(set(solutions)) == 16
    for u in solutions:
        for v in slow:
            assert gradient(near, v, u) == gradient(near, v)
        for v in fast:
            assert gradient(near, v, u) == 0
    assert set(design.minimum(slow, fast)) == {trial.A, trial.B}
    assert design.minimum(slow[:2], fast) == [trial.C]
    assert len(design.minimum(slow[2:], fast)) == 64


def test_passive_tie():
    near = readings.neighbours(1)
    v, _, _, lw = readings.masks(0)
    for u in (trial.A, trial.B):
        assert gradient(near, u) == v ^ lw
    assert gradient(near, 1 << 20, trial.A ^ trial.B) >> 23 & 1
    # Check every self-response through the available book by a separate
    # impulse calculation. An impulse here is the launch, not a later turn.
    for i in range(80):
        a, b = [readings.forecast(near, u, 1 << i, 11) for u in (trial.A, trial.B)]
        assert trial.trace(a, i) == trial.trace(b, i)
