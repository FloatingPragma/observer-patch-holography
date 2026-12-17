"""The booked one-stock clock of one cell: full exchange on every one of its thirty seams."""

import numpy as np

from model.executable_model.carrier import CELL_SEAMS

NAME = "reciprocal_seam.booked_hand"
LABELLING = CELL_SEAMS


def basis(cell):
    return [("port", i) for i in range(cell.n)]


def generator(cell):
    if cell.cells != 1:
        raise NotImplementedError("the booked clock is local to one holder")
    # Sum the individual internal exchange terms, as in the material clock.
    h = np.zeros((cell.n, cell.n))
    for a, b in LABELLING:
        h[a, a] += 0.5
        h[b, b] += 0.5
        h[a, b] -= 0.5
        h[b, a] -= 0.5
    return h


response = generator


def represent(rotation, cell):
    return np.eye(cell.n)[:, rotation]
