"""Exhaust the one-bit contact class as finite algebra, without simulating pages."""

from itertools import product

from . import reader, trial

# Keys are (action at states 0 and 1, next state at states 0 and 1).
# The counter changes only at a disagreement. Each row gives the mark, the
# oriented cycle and the predicted pairs of first positions at its receivers.
CYCLES = {
    ((0, 1), (1, 0)): (0, (12, 17, 16, 14), [(7, 10), (9, 10), (7, 10), (9, 10)]),
    ((1, 0), (1, 0)): (None, (0, 24, 14), [(5, 7)] * 3),
    ((0, 1), (1, 1)): (0, (4, 19, 8, 15), [(4, 7), (7, 8), (4, 7), (7, 8)]),
    ((1, 0), (0, 0)): (0, (8, 5, 10, 25), [(8, 10), (6, 7), (7, 8), (8, 9)]),
}


def by_edge(near, action, update, mark, source):
    state = {
        (a, b): int(mark in (a, b)) for a, row in enumerate(near) for b in row if a < b
    }
    x = y = {source}
    out = []
    for _ in range(10):
        z = x.copy()
        for (a, b), m in state.items():
            if (a in y) != (b in y):
                if action[m]:
                    z.symmetric_difference_update((a, b))
                state[a, b] = update[m]
        x, y = y, z
        out.append(z)
    return out


def by_word(near, action, update, mark, source):
    # Derive two response words in advance. Each receiver counts how
    # many disagreements it has already recorded on each of its contacts.
    table = []
    for m in range(2):
        bits = []
        for _ in range(10):
            bits.append(action[m])
            m = update[m]
        table.append(bits)
    history = [1 << source]
    for _ in range(10):
        y = history[-1]
        z = history[-2] if len(history) > 1 else y
        for a, row in enumerate(near):
            for b in row:
                pair = (1 << a) | (1 << b)
                if reader.parity(y & pair):
                    count = sum(reader.parity(t & pair) for t in history) - 1
                    z ^= table[int(mark in (a, b))][count] << a
        history.append(z)
    return history[1:]


def test_all_contact_rules():
    near = trial.neighbours(1)
    bits = tuple(product((0, 1), repeat=2))
    remaining = set(product(bits, repeat=2))
    for action, update in tuple(remaining):
        if action[0] == action[1]:
            remaining.remove((action, update))
        elif update[action.index(0)] == action.index(0):
            # Zero is absorbing in the unmarked case, or the three
            # edges incident on a single mark are permanently silent.
            mark = None if action[0] == 0 else 0
            launch = near[0][0]
            assert all(0 not in v for v in by_edge(near, action, update, mark, launch))
            remaining.remove((action, update))
    assert remaining == set(CYCLES)
    for (action, update), (mark, ring, expected) in CYCLES.items():
        first = {}
        for a in ring:
            out = by_edge(near, action, update, mark, a)
            words = by_word(near, action, update, mark, a)
            assert words == [sum(1 << j for j in v) for v in out]
            if (action, update) == ((0, 1), (1, 0)):
                assert tuple(words) == reader.forecast(near, 1 << mark, 1 << a, 10)
            for t, active in enumerate(out, 1):
                for b in active:
                    first.setdefault((a, b), t)
        observed = [
            (first[ring[i - 1], b], first[ring[(i + 1) % len(ring)], b])
            for i, b in enumerate(ring)
        ]
        assert observed == expected
        assert all(x < y for x, y in observed)
