"""Compute the twelve counter readings without using a science notebook."""

from collections import Counter
from itertools import combinations_with_replacement, product

RING = tuple(range(6))
HANDS = tuple(product(range(3), repeat=6))
PAIRS = tuple(combinations_with_replacement(RING, 2))
TARGET = 188
OFFERS = (0, 0, 0, 2, 2, 2, 4, 4, 4, 1, 1, 1)


def predict(hand, pair, offers=OFFERS, intervention="early"):
    # After commissioning each ring home has one resident and one returned grant.
    stock = [1] * 6
    doors = list(hand)
    incoming = [0] * 6

    def issue(i):
        if stock[i] == 0:
            return
        stock[i] -= 1
        door = doors[i]
        doors[i] = (door + 1) % 3
        if door == 1:
            incoming[i] += 1
        else:
            neighbour = (i + (1 if door == 0 else -1)) % 6
            stock[neighbour] += 1

    def clear():
        while any(stock):
            for i in RING:
                issue(i)

    if intervention != "lateSource":
        for i in pair:
            stock[i] += 1
    for i in offers:
        issue(i)
    if intervention == "lateMeter":
        clear()
    early = tuple(int(n > 0) for n in incoming)
    if intervention == "lateSource":
        for i in pair:
            stock[i] += 1
    clear()
    return (early, tuple(3 - n for n in incoming)), tuple(doors)


def enrolled():
    # A blank shot on a recurring opening returns the same six doors.
    return {predict(h, ())[1] for h in HANDS}


def catalogue(hand=HANDS[TARGET], offers=OFFERS, intervention="early"):
    return {p: predict(hand, p, offers, intervention)[0] for p in PAIRS}


def design():
    recurring = enrolled()
    assert len(recurring) == 320 and HANDS[TARGET] in recurring
    assert all(predict(h, ())[1] == h for h in recurring)
    histogram = Counter(len(set(catalogue(h).values())) for h in recurring)
    early_sweep = [tuple(RING), tuple(reversed(RING))]
    plain = [
        max(len(set(catalogue(h, moves).values())) for h in recurring)
        for moves in early_sweep
    ]
    return histogram, plain
