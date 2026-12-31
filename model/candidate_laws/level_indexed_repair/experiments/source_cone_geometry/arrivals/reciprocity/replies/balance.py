"""Spend the original opening budget on the longest guaranteed full train."""

from dataclasses import replace
from itertools import permutations
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
STATIONS = A["STATIONS"]


def provision(a):
    """Minimum initial holdings for r full turns. No reference to the test sites."""
    active = np.flatnonzero(a.active)
    lane = active % 2
    lost = (a.near[active] == a.sink).sum(axis=1)
    fixed = np.where(lane == 0, 4-lost, 1)
    r, rest = divmod(int(a.stock.sum()-fixed.sum()), int(lost.sum()))
    assert r >= 1
    stock = np.zeros_like(a.stock)
    stock[active] = fixed+r*lost
    # If the budget is not tight, leave the remainder in the opening.
    stock[active[0]] += rest
    assert int(a.stock.sum()) == int(stock.sum())
    return replace(a, stock=stock), r, rest


def capture():
    for seed, flip, control in ((1477, False, False), (1477, True, False),
                                (31091, False, False), (31091, True, False),
                                (1477, False, True)):
        ordinary = A["prepare"](level=3, placement=1, seed=seed, stock=4,
                                reverse_priority=flip)
        a, rounds, rest = provision(ordinary)
        assert (rounds, rest) == (128, 0)
        if control:
            a.stock[1310] -= 1
            a.stock[492] += 1
        assert int(a.stock.sum()) == 10200
        roles = [STATIONS] if control else permutations(STATIONS)
        yield A["series"](a, seed, flip, roles, 6*(rounds+2)) | {"control": control}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        sys.exit("Enable assertions. Use --record only for a new archive.")
    A["save"](HERE / "balanced.json.gz", list(capture()), bool(sys.argv[1:]))
