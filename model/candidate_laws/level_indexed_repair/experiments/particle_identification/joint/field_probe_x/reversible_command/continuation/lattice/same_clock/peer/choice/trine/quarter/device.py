"""Selectors for three identical facing pairs. All 64 writer choices are run."""

from itertools import product


def bits(x):
    return tuple((x >> i) & 1 for i in range(3))


def rotate(v):
    """One step on split instructions. Its square exchanges the first two."""
    a, b, c = bits(v)
    return (a ^ b ^ c) + 2 * c + 4 * a


def programs():
    for v, first, flip in product(range(8), range(8), range(2)):
        config = tuple(
            (x, x ^ y, x ^ z)
            for x, y, z in zip(bits(first), bits(v), bits(rotate(v)), strict=True)
        )
        yield f"{v}{first}{flip}", config, flip


def enroll(axis, minus=False):
    """Yield (split, first signs) for one source. Repetition means census weight."""
    if axis == "T":
        # Sixteen signed tickets. Reverse the total sign to prepare the antipode.
        tickets = [(1, 0)] * 2 + [(2, 0)] * 5 + [(5, 1)] * 4 + [(6, 1)]
        tickets += [(7, 0)] * 3 + [(7, 1)]
    else:
        steps = 0 if axis == 0 else (1, 4, 2, 7).index(axis)
        tickets = []
        for coin, side, spare in product(range(2), repeat=3):
            if axis == 0:
                a, b = (1, 1) if coin else (side, 1 - side)
            else:
                # Pin the first split as in the two-pair L preparation.
                a, b = (side if coin else 1), coin
            c = spare if a != b else 1
            v = a + 2 * b + 4 * c
            z = 0 if axis == 0 else a
            for _ in range(steps):
                v = rotate(v)
            tickets.append((v, z))
    for v, z in tickets:
        for a, b in product(range(2), repeat=2):
            yield v, a + 2 * b + 4 * (a ^ b ^ z ^ minus)
