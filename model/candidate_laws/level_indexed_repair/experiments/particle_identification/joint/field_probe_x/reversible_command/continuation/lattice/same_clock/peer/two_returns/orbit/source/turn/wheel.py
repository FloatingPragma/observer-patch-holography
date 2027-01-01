"""Predict local comparisons using only the two door arrangements and P's answers."""

from itertools import product


def cycle(chart, p, m, b, n):
    """Reduce the two branch registers to their measured cycle. No date assigned."""
    a, c = chart[m][0], chart[b][0]
    assert p in a and b in a and sorted(c) == [-1, -1, m]

    def weight(state):
        q, r, i, k = state
        return (q + 3 * r + i - 3 * (b in a[:i]) + 3 * k - (m in c[:k])) % 8

    def step(state):
        q, r, i, k = state
        output = [c[(k + j) % 3] for j in range(min(3, r))]
        back = m in output
        q += n + int(back)
        paid = [a[(i + j) % 3] for j in range(min(3, q))]
        after = (
            q - len(paid),
            r - len(output) + int(b in paid),
            (i + len(paid)) % 3,
            (k + len(output)) % 3,
        )
        assert weight(after) == (weight(state) + n) % 8
        return after, (p in paid, back, tuple(paid))

    states = set(product([0], range(2), range(3), range(3)))
    for _ in range(2):
        states = {step(s)[0] for s in states}
    assert {step(s)[0] for s in states} == states
    assert len(states) == 8 and {weight(s) for s in states} == set(range(8))
    for q, r, i, k in states:
        for extra, leaf in ((1, 0), (0, 1), (2, 0), (0, 2), (1, 2)):
            arm = (extra, r + leaf, i, k)
            for j in range(9):
                if arm in states:
                    break
                arm = step(arm)[0]
            assert arm in states
            if (extra, leaf) == (1, 0):
                assert j <= 4
    return {weight(s): s for s in states}, step


def wheel(chart, p, m, b, n):
    states, step = cycle(chart, p, m, b, n)
    return {a: step(z)[1] for a, z in states.items()}


def window(wheels, phases, j):
    """Eight ordinary turns ending at P receipt 32+12j, after j extra triples."""
    slow, fast = wheels
    x, y = phases

    def read(t):
        a = slow[(x + j + t - 1) % 8]
        b = fast[(y + j + 2 * (t - 1)) % 8]
        # Reports arriving at H come from leaf replies one ordinary turn earlier.
        replies = slow[(x + j + t - 2) % 8][1], fast[(y + j + 2 * (t - 2)) % 8][1]
        return (int(a[0]), int(b[0])), tuple(map(int, replies)), b[2]

    return tuple(zip(*(read(t) for t in range(25 + 12 * j, 33 + 12 * j)), strict=True))


def prices(pairs):
    return tuple(2 - a - b for a, b in pairs)


def decode(wheels, first):
    """A prior price strip selects two possible branches of the fast cycle."""
    options = [
        ph
        for ph in product(range(8), repeat=2)
        if prices(window(wheels, ph, 0)[0]) == first
    ]
    if len(options) != 2:
        raise ValueError("Price strip does not select one pair")
    a, b = options
    trial = [prices(window(wheels, ph, 1)[0]) for ph in options]
    i = next(j for j in range(8) if trial[0][j] != trial[1][j])
    return a, b, i, trial[0][i], trial[1][i]
