"""Repeat a neutral random preparation with fresh draws after its first close."""

from itertools import count, islice
from pathlib import Path
import sys
import numpy as np
from .. import run

BRANCHES = dict(a=None, b=9827)


def neutral():
    for seed in count(840001):
        # Only screen on the counts in the ordinary random opening.
        sample = np.random.default_rng(seed).integers(7, size=80)
        if 0 < (sample == 0).sum() == (sample == 6).sum():
            yield 1, seed


def starts():
    return list(islice(neutral(), 16))


if __name__ == "__main__":
    run.run(
        Path(sys.argv[1]),
        Path(sys.argv[2]),
        starts(),
        policies=("shuttle",),
        settings=tuple(BRANCHES),
        continuations=BRANCHES,
    )
