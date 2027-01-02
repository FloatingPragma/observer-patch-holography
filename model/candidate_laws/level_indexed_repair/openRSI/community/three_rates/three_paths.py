"""Exact path check for the conditional three-copy model in THREE_LOWER.md."""

from itertools import product
from math import prod

A, B, C = range(3)
WORDS = tuple(product((-1, 1), repeat=2))
QUESTIONS = tuple(product(range(2), repeat=2))
SETTINGS = tuple(product(QUESTIONS, repeat=3))
# Row tag and success probabilities in quarters. L is local word matching,
# P is a proposed half-rate copy and 0 always fails. Only LPP uses E.
ROWS = {
    "LPP": (2, 2, 2),
    "PPL": (2, 2, 1),
    "PLP": (2, 1, 2),
    "0PP": (0, 2, 2),
    "P00": (2, 0, 0),
    "0P0": (0, 2, 0),
    "00P": (0, 0, 2),
    "000": (0, 0, 0),
}


def policy(y):
    """Yield (copy, word) for a flag and (copy, index) for a sign."""
    a = yield A, y
    b = yield B, (y[1] if a else -y[1], -y[0])
    if a and b:
        z = yield A, 0
        c = yield C, (z, -z)
        if c:
            w = yield C, int(z < 0)
            yield B, int(z == w)
        else:
            yield B, int(z > 0)
    else:
        c = yield C, (1 if a else -1, 1 if b else -1)
        if c:
            w = yield C, int(not b)
            if a or b:
                yield A if a else B, int(w < 0)
        elif a or b:
            yield A if a else B, int(a)
    for h, ok in enumerate((a, b, c)):
        if not ok:
            yield h, 0  # Dummy on failure.


def play(y, cards, modes):
    """Stop at the next proposed query, or return all six calls."""
    words = [None] * 3
    flags = [None] * 3
    trace = []
    calls = policy(y)
    reply = None
    while True:
        try:
            h, x = calls.send(reply)
        except StopIteration:
            assert len(trace) == 6
            return tuple(trace)
        if isinstance(x, tuple):
            words[h] = x
            flags[h] = reply = cards[h][1] == x if modes[h] == "L" else modes[h] != "0"
        elif modes[h] == "P":
            return h, x, words[h][x]  # No mask read here.
        else:
            reply = cards[h][0][x] if flags[h] else 0
        trace.append((h, x, reply))


def simulate(y, cards, row):
    """Propose both, resolve the first, then test the last and rerun if needed."""
    modes = list(row)
    if "P" in modes:
        h, i, xi = play(y, cards, modes)
        modes[h] = "1" if cards[h][1][i] == xi else "0"
        if "P" in modes:
            k, j, eta = play(y, cards, modes)
            if cards[k][1][j] == eta:
                modes[k] = "1"
            else:
                modes[k], modes[h] = "0", "P"
                first, i, xi = play(y, cards, modes)
                assert first == h
                modes[h] = "1" if cards[h][1][i] == xi else "0"
    return play(y, cards, modes)


def tables():
    """Precompute Alice's outputs at all 64 settings before choosing Bob's word."""
    for cards in product(product(WORDS, repeat=2), repeat=3):
        bits = [
            tuple(int(u[i] * r[i] ** d < 0) for i, d in QUESTIONS) for u, r in cards
        ]
        # Slot 8*s+v encodes the setting s and the three negative-sign bits v.
        yield (
            cards,
            tuple(
                8 * s + a + 2 * b + 4 * c for s, (a, b, c) in enumerate(product(*bits))
            ),
        )


def records(y):
    """Enumerate ideal Bob paths directly from his three decoded replies."""
    paths = {}
    for signs in product((-1, 0, 1), repeat=3):
        cards = [((z, z), None) for z in signs]
        trace = play(y, cards, ["1" if z else "0" for z in signs])
        words = {h: x for h, x, _ in trace if isinstance(x, tuple)}
        replies = {h: (j, z) for h, j, z in trace if isinstance(j, int)}
        assert len(words) == len(replies) == 3
        assert tuple(replies[h][1] for h in range(3)) == signs
        constraints = []
        for setting in SETTINGS:
            mask = forced = 0
            for h, (i, d) in enumerate(setting):
                j, z = replies[h]
                if z and i == j:
                    mask |= 1 << h
                    forced |= int(z * words[h][j] ** d < 0) << h
            constraints.append((mask, forced))
        paths[trace] = signs, constraints
    assert len(paths) == 27
    return paths


def rerun_control():
    """Keeping the first proposed success after a rejection can be forbidden."""
    y = (1, 1)
    cards = [(y, (1, -1)), (y, y), (y, (-1, 1))]  # Outside E.
    assert play(y, cards, "0PP") == (C, 0, -1)
    assert play(y, cards, "0P1") == (B, 0, -1)
    assert play(y, cards, "00P") == (C, 1, -1)
    assert simulate(y, cards, "0PP") == play(y, cards, "000")
    stale = play(y, cards, "001")
    assert (C, (-1, -1), True) in stale and (C, 1, 1) in stale
    u, r = cards[C]
    assert u[1] * r[1] == 1  # Stale path would require -1 on (1, 1).


def check():
    rerun_control()
    shared = list(tables())
    assert len(shared) == 4096
    for y in WORDS:
        paths = records(y)
        groups = {True: [], False: []}
        for cards, slots in shared:
            r = cards[A][1]
            groups[r[0] * y[0] == r[1] * y[1]].append((cards, slots))
        assert len(groups[True]) == len(groups[False]) == 2048
        for row, rates in ROWS.items():
            counts = {trace: [0] * 512 for trace in paths}
            for cards, slots in groups[row == "LPP"]:
                bins = counts[simulate(y, cards, row)]
                for k in slots:
                    bins[k] += 1
            for trace, (signs, constraints) in paths.items():
                # Each sign has probability r/8, a failure has (8-2r)/8.
                n = (2048 // 8**3) * prod(
                    r if z else 8 - 2 * r for r, z in zip(rates, signs)
                )
                bins = counts[trace]
                for s, (mask, forced) in enumerate(constraints):
                    free = 3 - mask.bit_count()
                    unit, rem = divmod(n, 1 << free)
                    assert rem == 0
                    for v in range(8):
                        wanted = unit if v & mask == forced else 0
                        assert bins[8 * s + v] == wanted, (y, row, trace, s, v)
    print(
        "4 first words, 4096 shared tables, 8 rows, 27 paths, 64 settings and 8 outputs."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
