"""Recover both surveys from two local periods without the common trigger."""

from collections import Counter
from fractions import Fraction as F


def period(w):
    """Length minus longest proper prefix that is also a suffix."""
    border = [0] * len(w)
    for i in range(1, len(w)):
        j = border[i - 1]
        while j and w[i] != w[j]:
            j = border[j - 1]
        border[i] = j + int(w[i] == w[j])
    return len(w) - border[-1]


def observe(tape, slots, peers):
    assert len(tape) % 2 == 0
    word = list(zip(tape[::2], tape[1::2], strict=True))[100:]
    cut = 3 * len(word) // 4
    train = word[:cut]
    p = period(train)
    assert 0 < p < cut
    motif = train[:p]
    assert all(word[i] == motif[i % p] for i in range(cut, len(word)))
    assert all(a >= 3 and b < 3 for a, b in word)
    issues = Counter(b for a, b in motif)
    arrivals = Counter(a for a, b in motif)
    turns = issues[0]
    assert turns == issues[1] == issues[2]
    totals = tuple(arrivals[slots[v]] for v in peers)
    assert sum(totals) == 3 * turns
    # Slide the origin through the entire tested word including the tail.
    for i in range(p, len(word)):
        assert word[i] == word[i - p]
    return turns, totals, len(word) - cut


def infer(x, y, gram):
    tx, (one, two, from_y), hx = x
    ty, (six, eight, from_x), hy = y
    assert F(from_y, tx) * F(from_x, ty) == 1
    # Only the known entrance-side segment of two three-door workers is used.
    branch = 1 / (3 - F(1, 3))
    to_x = 1 / (3 - branch - F(eight, ty))
    a = gram([F(one, tx), F(two, tx), to_x])
    b = gram([branch, F(eight, ty), F(from_x, ty)])
    assert F(from_x, ty) == 1 / (3 - F(one, tx) - F(two, tx))
    assert six > ty  # Naive assignment of the powered side as passive exceeds one.
    wrong = [F(six, ty), F(eight, ty), F(from_x, ty)]
    assert 3 - sum(wrong) == 0  # Singular even before inferring lengths.
    # Each Y block hears six. At worker six the other neighbour is
    # seven, with one exit and the input. Eliminate both turns.
    entrances = 8 * six - 3 * ty
    return a, b, entrances, hx + hy


def shifted(doors, tour, visits):
    """Use the held entrance marks only to check the registration."""
    n = len(tour)

    def points(s, b, j):
        return doors[b][s[b]] == j

    counts = []
    for k in (-1, 0, 1):
        failed = sum(
            points(s, 0, 3) and points(tour[(i + k) % n], 3, 0)
            for i, s in enumerate(tour)
        )
        counts.append(failed)
    assert counts == [0, 0, 324]
    touches, sent, heard = zip(*visits, strict=True)
    assert sent == heard and sum(sent) == 846 and max(sent) == 1
    mistakes = [
        sum(sent[i] != heard[(i + k) % n] for i in range(n)) for k in (-1, 0, 1)
    ]
    p = period(sent)
    rotations = n // p if n % p == 0 else 1
    assert mistakes == [1692, 0, 1692] and rotations == 1
    print("Crossings, mismatches and admissible rotations", mistakes, rotations)
    touched = Counter((0 in v, 3 in v) for v in touches)
    print("One-step conflicts", counts, "touches", touched)
    assert touched == {(False, False): 10279, (False, True): 985, (True, True): 846}
    return counts, touched


def joint(x, y):
    """A further prediction on the same comparisons, including opposite arms."""
    tx, (one, two, _), _ = x
    ty, (_, eight, _), _ = y
    return response({1: F(one, tx), 2: F(two, tx), 6: F(3, 8), 8: F(eight, ty)})


def response(r):
    # Eliminate the passive branches. A unit at an outer station sends
    # r[j] to the centre, plus a local response on its own diagonal.
    r = {i: r[i] for i in (1, 2, 6, 8)}
    a, b = 3 - r[1] - r[2], 3 - r[6] - r[8]
    den = a * b - 1
    central = {(0, 0): b, (3, 3): a, (0, 3): 1, (3, 0): 1}
    home = {0: 0, 1: 0, 2: 0, 3: 3, 6: 3, 8: 3}
    return {
        (i, j): r.get(i, 1) * r.get(j, 1) * central[u, v] / den
        + (r.get(i, 0) if i == j else 0)
        for i, u in home.items()
        for j, v in home.items()
    }


def five(m):
    """Stress test of one flat chart of work distances through five observers."""

    def g(i, j):
        return m[i, j] - m[0, j] - m[i, 0] + m[0, 0]

    a, b, c = g(1, 1), g(1, 3), g(3, 3)
    assert a > 0 and a * c > b * b

    def residual(i, j):
        # Orthogonal complement to the plane through 0, 1, 3.
        proj = (
            c * g(1, i) * g(1, j)
            - b * (g(1, i) * g(3, j) + g(3, i) * g(1, j))
            + a * g(3, i) * g(3, j)
        ) / (a * c - b * b)
        return g(i, j) - proj

    u, v, w = residual(2, 2), residual(6, 6), residual(2, 6)
    assert (u, v, w) == (F(987, 1919), F(1833, 3838), F(180, 1919))
    assert u * v - w * w == F(9, 38)
