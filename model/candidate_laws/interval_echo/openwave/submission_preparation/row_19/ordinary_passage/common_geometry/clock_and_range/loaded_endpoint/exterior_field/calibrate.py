"""Independent ordinary first-exit, visit and return races at both source endpoints."""

import argparse
from pathlib import Path
import numpy as np

from model.executable_model import federation
from ....acquire import store_or_check
from ..apparatus import ports
from .passage import distances, pulses, routes

HERE = Path(__file__).resolve().parent
N = 2**34
SEED = 2170395


def race(rng, vertices, table, start, stop):
    interior = len(table)
    stock = np.zeros(len(vertices), dtype=np.int64)
    stock[np.flatnonzero(vertices == start)[0]] = N
    stopped = 0
    steps = 0
    trap = None if stop is None else np.flatnonzero(vertices == stop)[0]
    while stock[:interior].any():
        live = stock[:interior].copy()
        stock[:interior] = 0
        for j, dest in enumerate(table.T):
            draw = rng.binomial(live, 1 / (6 - j)) if j < 5 else live
            np.add.at(stock, dest, draw)
            if j < 5:
                live -= draw
        if trap is not None:
            stopped += int(stock[trap])
            stock[trap] = 0
        steps += 1
        if steps > 100_000:
            raise RuntimeError("Ordinary first-arrival race retained material")
    assert sum(stock) + stopped == N
    return dict(early=stopped, rim=stock[interior:].tolist(), appointments=steps)


def run():
    rng = np.random.default_rng(SEED)
    pulses()
    boards = {}
    for level in (0, 1):
        car = federation(level)
        x, w, _ = ports(car)
        d = distances(car, w)
        panels = {}
        for R in (2, 4, 6):
            v, table = routes(car, x, w, d, R, False)
            banks = {}
            for origin, other, label in ((w, x, "w"), (x, w, "x")):
                banks[label] = {
                    name: race(rng, v, table, origin, stop)
                    for name, stop in (
                        ("exit", None),
                        ("return", origin),
                        ("cross", other),
                    )
                }
            panels[str(R)] = dict(rim=v[len(table) :].tolist(), launch=banks)
        boards[str(car.cells)] = panels
    return dict(seed=SEED, starts=N, boards=boards)


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("--write", action="store_true")
    opts = a.parse_args()
    store_or_check(HERE / "calibrations.json", run(), opts.write)
    print(
        "Verified first returns, first visits and exit addresses for both ordinary launches."
    )
