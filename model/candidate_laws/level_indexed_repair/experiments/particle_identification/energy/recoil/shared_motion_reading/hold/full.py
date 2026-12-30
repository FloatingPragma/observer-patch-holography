"""Independently assemble all 5,120 Level 4 homes and compare their paid tickets."""

from dataclasses import replace
from functools import cache
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
SIDE = run_path(str(HERE / "side.py"))
LAB = SIDE["LAB"]
ORDERS = run_path(str(HERE / "orders.py"))
BASE = ORDERS["BASE"]
load = BASE["load"]
from opening import prepare  # noqa: E402


@cache
def sphere(order):
    return prepare(4, stock=1, reverse_priority=not order)


def remount(order):
    # Copy prepared vacancies and ready sides, never a later payment.
    def prepare_scene(opening, pos):
        full = sphere(order)
        assert full.names == list(range(5120)) and full.sink == 10240
        stock, hand = full.stock.copy(), full.hand.copy()
        for u, i in pos.items():
            assert full.active[u] and not full.mask[u]
            stock[u] = opening.a.stock[i]
            hand[u] = opening.a.hand[i]
        mesh = replace(full, stock=stock, hand=hand)
        return LAB["W"].Settlement(mesh), {u: u for u in pos}
    return prepare_scene


def check():
    old = load(BASE["ROUND"] / "books.json.gz")
    side = load(HERE / "side.json.gz")
    counts = [0, 0]
    for archive in ("books", "pilot"):
        for key, records in load(HERE / f"{archive}.json.gz").items():
            lane, length, _, clock, order = key.split("/")
            n, order = int(length), int(order)
            trial = old[key]
            line = [u ^ int(lane) for u in SIDE["GUIDES"][n]]
            fork = trial["path"][-1]
            priority = list(map(int, sphere(order).priority[line[0]]))
            distance = ORDERS["selected_length"](n, priority, fork, line[1])
            for name, row in records.items():
                meters = [None]
                if (archive, n) == ("books", 3):
                    meters.append(SIDE["mount"](int(lane), n, order, distance))
                for i, meter in enumerate(meters):
                    result, bank = LAB["run"](key, trial, name, False, meter,
                                              remount=remount(order))
                    assert bank.settled and bank.a.level == 4 and not bank.stock[-1]
                    assert set(np.flatnonzero(bank.credit + bank.debit)) == set(result["pages"])
                    # Round-trip integer address keys through the archive format.
                    got = json.loads(json.dumps(result))
                    expected = row if not i else side[key][str(distance)][name]
                    assert all(got[k] == expected[k] for k in ("pages", "tests", "controls"))
                    if not i:
                        assert BASE["read"](trial, got, clock) == BASE["read"](trial, row, clock)
                    else:
                        pilot, first = ORDERS["meter"](got, line, trial, row, distance)
                        assert pilot == "return" and first == (name == "early")
                    counts[i] += 1
    assert counts == [48, 12]
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    print(check(), "complete Level 4")
