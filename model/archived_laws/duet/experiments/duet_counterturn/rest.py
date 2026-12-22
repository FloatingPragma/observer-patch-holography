"""At rest: read each orientation directly, with no supplied moving frame."""

from math import log, pi
import numpy as np
from . import score, reader, release, bounds


def constant_price(book, rows, side, price):
    idx = np.arange(len(book.moves))[rows]
    rates = book.questions[idx, side]
    idx = idx[(rates.sum(axis=1) == rates[:, price]) & (book.moves[idx, side] == 0)]
    # At home zero the only affordable approved load turn for the
    # floor or all-three-halves case is the final strict turn, port 1.
    turns = book.settings[idx] * 2 - 1
    n = book.ticks[idx, side, price]
    tags = book.tags[1, idx, side]
    # The upper port-1 weight on e4 is 1/2. Total signed angle on
    # its image is the charge response plus this measured turn.
    c = np.full(len(n), 0.5)
    z = (2 * tags - 1) * 0.5 * np.exp(-1j * turns * pi / 6)
    return c, z, n * (1 - 2 * side), np.zeros_like(n)


def limit(inputs, guess):
    ref = score.likelihood(inputs, guess, 0)
    # Use 200, accounting for two regions in this separate comparison.
    cells, survivors, box = bounds.cover(
        inputs, ref - log(2), resolution=0.000025, constant=True
    )
    if not survivors:
        raise ValueError("No surviving angle")
    return len(inputs[0]), ref, box[0]


def panel():
    main = reader.read()
    high = reader.read(True)
    step = score.calibration(main)[2]
    q0 = constant_price(main, slice(3 * release.COPIES, None), 0, 0)
    q3 = constant_price(high, slice(0, release.WAIT_COPIES), 0, 3)
    reported = []
    for q, r in ((q0, step[0]), (q3, step[3])):
        reported.append(limit(q, r))
    combined = tuple(np.concatenate((a, b)) for a, b in zip(q0, q3, strict=True))
    ref = sum(x[1] for x in reported)
    return reported, bounds.cover(combined, ref, constant=True)


if __name__ == "__main__":
    print(panel())
