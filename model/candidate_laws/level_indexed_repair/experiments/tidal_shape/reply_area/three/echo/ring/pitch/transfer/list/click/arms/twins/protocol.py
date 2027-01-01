"""Local preparations and trial domains on the existing eight-worker chart."""

from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE.parent / "echo.py"))
P = E["P"]
IDS = P["IDS"]
PAIR = (21, 38)
FIRST = P["FIRST"]
BUDGET = 600
TURNS = 160


def openings():
    for variations in product(range(3), repeat=4):
        hand = list(FIRST)
        for u, v in zip((8, 23, 10, 3), variations, strict=True):
            hand[IDS.index(u)] = v
        yield tuple(hand)


def cases():
    # Include the pilot comparison of every site pair, even if its opening doors
    # do not both lead out. Only sell isolated jobs when both do lead out.
    occupied = ((), (21,), (38,), PAIR)
    for hand in openings():
        for fill in occupied:
            yield hand, PAIR, fill, 0
    for pair in combinations(IDS[1:7], 2):
        if pair != PAIR:
            for fill in ((), pair[:1], pair[1:], pair):
                yield FIRST, pair, fill, 0
    for i, j in product(range(3), repeat=2):
        hand = (i, *FIRST[1:7], j)
        for fill in occupied:
            if hand != FIRST:
                yield hand, PAIR, fill, 0
            for mark in range(64, 68):
                yield hand, PAIR, fill, mark
