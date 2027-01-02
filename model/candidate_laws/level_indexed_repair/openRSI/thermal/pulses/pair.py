"""Two non-donor meters, exact ambiguity and an unmarked follow-up on 1486."""

from itertools import product
from pathlib import Path
from runpy import run_path

S = run_path(str(Path(__file__).resolve().parents[1] / "standalone.py"))
D = S["DOORS"]
A, B = 3, 10
METERS = (8, 23)
OUTSIDE = tuple(i for i in D if i not in (A, B))


def offset(a, b):
    return a - (b == 2), b - (a >= 1)


OFFSETS = {offset(a, b) for a, b in product(range(3), repeat=2)}


def trace(h, x, y, rev):
    """B first. Each unit clears on its own, with no marks in any book."""
    hand = dict(zip(D, h, strict=True))
    words = {u: bytearray() for u in D}
    for donor in [B] * y + [A] * x:
        for u, word in S["pay"](hand, donor, rev).items():
            words[u].extend(word)
    return tuple(hand.values()), tuple(bytes(words[u]) for u in OUTSIDE)


def readings(w, v, rev):
    p = w.count(3 + S["SLOTS"][rev, 8].index(A))
    q = w.count(D[8].index(A))
    r = v.count(3 + S["SLOTS"][rev, 23].index(B))
    s = v.count(D[23].index(B))
    return 3 * p - r - q, 3 * r - p - s


def phase(h):
    a, b = ((h[tuple(D).index(u)] - 1) % 3 for u in (A, B))
    return offset(a, b)


def witnesses(c, start, rev):
    before, middle = set(), set()
    for a, b in OFFSETS:
        x, y = 3 - c + a, 3 + c + b
        h, words = trace(start, x, y, rev)
        assert phase(h) == (a, b) and phase(start) == (1 + c, -c)
        assert all(words)
        before.add(words)
        u, v = readings(*(words[OUTSIDE.index(u)] for u in METERS), rev)
        assert (x, y) == (u - 1 - c + a, v + c + b)
        # Complete to (5-c,5+c) and compare the extra words separately.
        middle.add(trace(h, 5 - c - x, 5 + c - y, rev))
    assert len(before) == len(middle) == 1
    h, _ = middle.pop()
    assert trace(h, 15 + c, 15 - c, rev)[0] == start
    for omit, x, y, dx, dy in ((8, 3 - c, 3 + c, 3, 0), (23, 2 - c, 6 + c, 0, 3)):
        short = trace(start, x, y, rev)[1]
        long = trace(start, x + dx, y + dy, rev)[1]
        assert [u for u, a, b in zip(OUTSIDE, short, long, strict=True) if a != b] == [
            omit
        ]


def graph():
    """Both single-unit actions and the two signed outputs at each clearance."""
    states = [h for h in product(range(3), repeat=8) if S["cleared"](h)]
    idx = {h: i for i, h in enumerate(states)}
    assert len(states) == 2080 and all(h in idx for h in S["START"])
    arrows = {}
    for donor in (A, B):
        rows = []
        for h in states:
            hand = dict(zip(D, h, strict=True))
            books = S["pay"](hand, donor)
            rows.append((idx[tuple(hand.values())], bytes(books[8]), bytes(books[23])))
        arrows[donor] = rows
    return states, arrows[A], arrows[B]


def then(first, second):
    """No delimiters between the two runs in either observed word."""
    return [(second[i][0], u + second[i][1], v + second[i][2]) for i, u, v in first]


def repeat(action, n):
    assert n > 0
    if n == 1:
        return action
    half = repeat(action, n // 2)
    twice = then(half, half)
    return then(twice, action) if n % 2 else twice


def decoder(states, action):
    # Keyed only by the two observed words. The next phase is useful if
    # this probe precedes the exposure. Normalize priority before lookup.
    lookup = {
        (a, b): (phase(h), phase(states[i]))
        for h, (i, a, b) in zip(states, action, strict=True)
    }
    assert len(lookup) == 2080
    return lookup


# Number positions by (i,j) in Z/1040 x Z/2. A adds (1,0), B adds (51,1).
PERIOD = 1040
RING = (1 << PERIOD) - 1


def labels(a, b):
    ids = {}
    h = 0
    for j in range(2):
        for i in range(PERIOD):
            ids[h] = ((i + 51 * j) % PERIOD, j)
            h = a[h][0]
        h = b[h][0]
    assert len(ids) == 2080
    for h, (i, j) in ids.items():
        assert ids[a[h][0]] == ((i + 1) % PERIOD, j)
        assert ids[b[h][0]] == ((i + 51) % PERIOD, 1 - j)
    return ids


def back(mask, n, m):
    """Preimage of a set under n steps A and m steps B in either order."""
    k = (n + 51 * m) % PERIOD

    def rotate(row):
        return (row >> k) | ((row << (PERIOD - k)) & RING)

    low, high = rotate(mask & RING), rotate(mask >> PERIOD)
    return ((low << PERIOD) | high) if m % 2 else ((high << PERIOD) | low)


def masks(a, b):
    ids = labels(a, b)

    def encode(condition):
        return sum(1 << (i + j * PERIOD) for h, (i, j) in ids.items() if condition(h))

    ab, ba = then(a, b), then(b, a)
    silent_a = encode(lambda h: not any(a[h][1:]))
    silent_b = encode(lambda h: not any(b[h][1:]))
    defect = encode(lambda h: ab[h] != ba[h])
    assert [v.bit_count() for v in (silent_a, silent_b, defect)] == [911, 911, 48]
    return silent_a, silent_b, defect


def one_switch(sa, sb, d):
    # Unions of shifted noncommuting squares along a straight segment.
    along_a, along_b = [0], [0]
    for k in range(271):
        along_a.append(along_a[-1] | back(d, k, 0))
        along_b.append(along_b[-1] | back(d, 0, k))
    possible = []
    for n in range(272):
        for m in range(272 - n):
            x = sa & back(sa, n, m)
            y = sb & back(sb, n, m)
            if not (x & ~back(along_b[m], n, 0) or y & ~along_a[n]):
                possible.append((A, n, m))
            if n + m <= 249 and not (x & ~along_b[m] or y & ~back(along_a[n], 0, m)):
                possible.append((B, m, n))
    assert sorted(possible) == [(A, 162, 109), (B, 112, 137)]


def interleaved(sa, sb, d):
    # Optimistically count repeated hits on an already separated pair again.
    g = [[back(d, i, j) for j in range(46)] for i in range(46)]
    for length in range(46):
        for n in range(length + 1):
            m = length - n
            x = sa & back(sa, n, m)
            y = sb & back(sb, n, m)
            if x.bit_count() > 48 * m or y.bit_count() > 48 * n:
                continue
            best = [0] * (m + 1)
            for i in range(n + 1):
                for j in range(m + 1):
                    best[j] = max(
                        best[j] + (y & g[i - 1][j]).bit_count() if i else 0,
                        best[j - 1] + (x & g[i][j - 1]).bit_count() if j else 0,
                    )
            assert best[-1] < x.bit_count() + y.bit_count()


def check():
    assert len(OFFSETS) == 8
    assert len({(a - c, b - d) for a, b in OFFSETS for c, d in OFFSETS}) == 25
    for c, start in enumerate(S["START"]):
        for rev in (False, True):
            witnesses(c, start, rev)
    print("8 pairs at a clearance and 25 on an interval. Both commands and priorities.")
    states, a, b = graph()
    # Distinct words alone. Do not include state indices in the answer.
    decoder(states, then(repeat(b, 112), repeat(a, 137)))
    decoder(states, then(repeat(a, 162), repeat(b, 109)))
    sets = masks(a, b)
    one_switch(*sets)
    interleaved(*sets)
    print("Exact one-switch costs 249 and 271. Any order needs at least 46 units.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
