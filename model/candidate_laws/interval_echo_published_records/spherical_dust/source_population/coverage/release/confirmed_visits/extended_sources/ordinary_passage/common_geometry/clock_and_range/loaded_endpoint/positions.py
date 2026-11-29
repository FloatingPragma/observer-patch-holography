"""Count arrivals at the inner port following a localized release or a source-only control."""

import argparse
import numpy as np

from model.executable_model import federation
from ...acquire import binomial, ordinary, store_or_check
from ..motion import propagate
from ..measure import CLOCK, clocks
from .apparatus import ports
from .flight import graph
from .measure import HERE, N, SETTINGS, enroll

TIMES = (1 / 32, 1 / 16, 1 / 8)
DEPTH = 8


def arrival(car, y, s, t, k, bit, launch, *, quiet_private=False):
    x, w, _ = ports(car)
    if not launch and t != s:
        return np.zeros(len(TIMES))
    result = np.zeros(len(TIMES))
    for parity in range(1 + bit):
        op, states, _ = graph(
            car,
            x,
            y,
            w,
            s,
            t if launch else 0,
            k,
            bit,
            parity,
            depth_limit=DEPTH,
            launch_sites=(y,) if launch else (w,),
            quiet_private=quiet_private,
        )
        inside = np.array(
            [st[0] == x or (launch and t == s and st[1] == x) for st in states]
        )
        wave = np.zeros(len(states), complex)
        wave[0] = 1
        for j, v in enumerate(propagate(op, wave, TIMES)):
            assert abs(np.vdot(v, v) - 1) < 7e-12
            result[j] += np.sum(abs(v[inside]) ** 2) / (1 + bit)
    return result


def run(*, quiet_private=False, seed=3897492):
    rng = np.random.default_rng(seed)
    pulse, _ = ordinary.transport.source.native_apparatus()
    bank = dict(
        starts=N,
        clock_starts=CLOCK,
        times=TIMES,
        clocks=clocks(TIMES, rng),
        depth=DEPTH,
        boards={},
    )
    for level, k in ((0, 8), (1, 8), (0, 7)):
        car = federation(level)
        _, _, receivers = ports(car)
        boards = {}
        for name, y in receivers.items():
            boards[name] = {}
            for s in (-1, 1):
                modes = {}
                for launch in (False, True):
                    curves = {
                        (bit, t): arrival(
                            car, y, s, t, k, bit, launch, quiet_private=quiet_private
                        )
                        for bit in (0, 1)
                        for t in (-1, 0, 1)
                    }
                    rows = {}
                    for setting in SETTINGS:
                        values = []
                        for j in range(len(TIMES)):
                            _, strata = enroll(rng, pulse, setting)
                            successes = np.zeros((4, 3), dtype=np.int64)
                            for word, col in np.argwhere(strata):
                                successes[word, col] = binomial(
                                    rng,
                                    strata[word, col],
                                    curves[word // 2, col - 1][j],
                                )
                            values.append(
                                dict(source=strata.tolist(), arrived=successes.tolist())
                            )
                        rows[setting] = values
                    modes["released" if launch else "source_only"] = rows
                boards[name][str(s)] = modes
        bank["boards"][f"{car.cells}_{k}"] = boards
    return bank


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    store_or_check(HERE / "position_records.json", run(), a.write)
    print(
        "Verified localized releases and matched source-only arrivals at every registered appointment."
    )
