"""Nonadaptive payments at the direct contacts of P and H."""

from itertools import product

# B, outer B, D, outer D. Each row costs six on the way in and six out.
PREPARE = {
    "Z": (2, 1, 0, 3),
    "L": (5, 1, 0, 0),
    "R": (1, 2, 1, 2),
    "T": (4, 0, 2, 0),
    "S": (2, 1, 3, 0),
}
UNDO = {
    "Z": (0, 1, 4, 1),
    "L": (5, 1, 0, 0),
    "R": (0, 3, 0, 3),
    "T": (0, 4, 0, 2),
    "S": (0, 1, 5, 0),
}
TURN = ((2, 0, 0, 2), (0, 2, 2, 0))
HOLD = ((2, 2, 0, 0), (0, 0, 2, 2))
CUTS = (64, 96, 160, 192, 256, 288, 352, 384)


def cases():
    return product(PREPARE, (0, 1), (0, 1))


def name(axis, pole, first):
    return axis + str(pole) + str(first)


def opening(axis, pole):
    # A and B fixed. Shift both C and D by four at fixed cost for the antipode.
    return [
        1025,
        1025,
        1,
        1,
        3,
        1,
        3 + 2 * pole + int(axis != "Z"),
        3 - 2 * pole,
        3 + 2 * pole,
        3 - 2 * pole,
    ]


def actions(axis, first):
    def grants():
        for apply in (first, 1 - first):
            yield PREPARE[axis]
            yield from TURN if apply else HOLD
            yield UNDO[axis]

    return [[0, 0, b, x, 0, 0, d, y] for b, x, d, y in grants()]
