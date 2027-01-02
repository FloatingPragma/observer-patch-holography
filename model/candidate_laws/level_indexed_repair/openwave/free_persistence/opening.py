"""Rebuild the declared Level 0 opening without NumPy or the simulator.

The input shared with screen.py is the oriented numbering of the 20 faces.
The only random operations needed from the archived NumPy default_rng are
a one-word seed, five different faces (placement 1), and ternary hands
(seed 5007). Neither the contact books nor their opening rows seed the draws.
"""

# fmt: off
FACES = (
    (0, 1, 2), (0, 3, 1), (0, 2, 4), (0, 6, 3), (0, 4, 6),
    (1, 5, 2), (1, 3, 7), (1, 7, 5), (2, 8, 4), (2, 5, 8),
    (3, 6, 9), (3, 9, 7), (4, 10, 6), (4, 8, 10), (5, 7, 11),
    (5, 11, 8), (6, 10, 9), (7, 9, 11), (8, 11, 10), (9, 10, 11),
)
# fmt: on
MASK32 = (1 << 32) - 1


def seed_words(seed):
    """SeedSequence's four-word pool for a single unsigned 32-bit seed."""
    factor = 0x43B0D7E5

    def mix(value, multiplier):
        nonlocal factor
        value ^= factor
        factor = (factor * multiplier) & MASK32
        x = (value * factor) & MASK32
        return x ^ (x >> 16)

    pool = [mix(x, 0x931E8875) for x in (seed, 0, 0, 0)]
    for i in range(4):
        for j in range(4):
            if i != j:
                y = mix(pool[i], 0x931E8875)
                x = (0xCA01F9DD * pool[j] - 0x4973F715 * y) & MASK32
                pool[j] = x ^ (x >> 16)
    factor = 0x8B51F9DD
    words = [mix(x, 0x58F38DED) for x in pool * 2]
    return [lo + (hi << 32) for lo, hi in zip(words[::2], words[1::2])]


def draws(seed):
    """PCG64 XSL-RR, consumed in low then high 32-bit halves."""
    a, b, c, d = seed_words(seed)
    mult = 47026247687942121848144207491837523525
    mod = 1 << 128
    inc = (c << 65) + (d << 1) + 1
    state = (mult * ((a << 64) + b + inc) + inc) % mod
    while True:
        state = (mult * state + inc) % mod
        x = (state ^ (state >> 64)) & ((1 << 64) - 1)
        r = state >> 122
        word = (x >> r) | (x << (64 - r))
        yield word & MASK32
        yield (word >> 32) & MASK32


def below(stream, n):
    """Unbiased multiply-high selection in range(n)."""
    for value in stream:
        product = n * value
        if (product & MASK32) >= (1 << 32) % n:
            return product >> 32
    raise ValueError("No draw available")


def sources():
    """Floyd sampling followed by the shuffle of the five selected faces."""
    stream = draws(1)
    faces = []
    for j in range(15, 20):
        i = below(stream, j + 1)
        faces.append(j if i in faces else i)
    for j in range(4, 0, -1):
        i = below(stream, j + 1)
        faces[j], faces[i] = faces[i], faces[j]
    return faces


def check(opening, doors):
    """Compare all 38 opening entries and their 114 ordered exits."""
    sides = [[(a, b), (b, c), (c, a)] for a, b, c in FACES]
    owner = {edge: h for h, row in enumerate(sides) for edge in row}
    assert len(owner) == 60
    across = [[owner[b, a] for a, b in row] for row in sides]

    # At Level 0 each face is one home, so fractional offsets have no
    # effect. There is no regular drain. Take the last unprotected home.
    labels = {2 * h: 1 << i for i, h in enumerate(sources())}
    protected = {0, across[0][1]} | {u // 2 for u in labels}
    drain = max(set(range(20)) - protected)
    assert drain == 19
    # The reader maps a null peer to 38. The native array's padding
    # and the two non-working lanes of home 19 have no opening entries.
    assert len(opening) == len(doors) == 38
    stream = draws(5007)
    for u, rows in enumerate(opening):
        h, lane = divmod(u, 2)
        assert rows[0] == {
            "kind": "opening",
            "owner": [str(h), lane],
            "version": 0,
            "clock": {"credit": 0, "laps": 0, "sector": 0},
            "stock": 4,
            "hand": below(stream, 3),
            "labels": labels.get(u, 0),
        }
        assert doors[u] == [38 if v == drain else 2 * v + 1 - lane for v in across[h]]
