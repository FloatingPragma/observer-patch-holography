"""Editable classical example. Each home remembers only its own contacts.

The scheduler offers every external seam once per shuffled round. Stop after
a round with no vacancy or no double, checking the opening first. This is a
tutorial with a supplied stop test, no clock calibration and no seal protocol.
"""

from random import Random


def repair(left, right, rng):
    """Balance the load and toss a fresh coin for an odd remainder."""
    half, spare = divmod(left + right, 2)
    take = rng.randrange(2) if spare else 0
    return half + take, half + spare - take


def remember(journal, peer, before, other, after, theirs):
    """Append one local observation, with this home first."""
    journal.append(
        dict(
            version=len(journal) + 1,
            peer=peer,
            before=[before, other],
            after=[after, theirs],
        )
    )


def run(board, *, level, seed, observer):
    rng = Random(seed)
    loads = [rng.choice((0, 1, 1, 1, 1, 1, 2)) for _ in range(board.cells)]
    journals = [[] for _ in loads]
    opening = loads[observer]
    edges = [(a // 12, b // 12) for a, b in board.external]
    for rounds in range(10001):
        if 0 not in loads or 2 not in loads:
            return dict(opening_load=opening, records=journals[observer])
        if rounds == 10000:
            break
        rng.shuffle(edges)
        for i, j in edges:
            a, b = loads[i], loads[j]
            x, y = repair(a, b, rng)
            remember(journals[i], j, a, b, x, y)
            remember(journals[j], i, b, a, y, x)
            loads[i], loads[j] = x, y
    raise RuntimeError(
        "example stopped at its round limit without certifying settlement"
    )
