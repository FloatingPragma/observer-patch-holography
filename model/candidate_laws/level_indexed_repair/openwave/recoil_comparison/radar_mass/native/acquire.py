"""Two native round trips from the same observer on a prepared complete sphere."""

import argparse
import ctypes
from dataclasses import replace
from functools import cache
import gzip
from itertools import pairwise
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
sys.path.insert(0, str(LAW))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import FIELDS, Settlement, View, native  # noqa: E402
from opening import prepare  # noqa: E402

G, L, H, C = 4147, 4684, 4687, 4697
ROUTES = {"A": (4129, 4134, 4133, 4156, G), "B": (4156, 4159, 4156, G)}


@cache
def initial(order, source, matched=False):
    opening = prepare(
        4, seed=6275, placement=1, stock=1, reverse_priority=order == "reversed"
    )
    stock, hand = opening.stock.copy(), opening.hand.copy()
    assert opening.near[L].tolist() == [G, H, C]
    stock[G] = stock[H] = 0
    if matched:
        stock[4682] = 0
    route = ROUTES.get(source, ROUTES["A"])
    for u, v in reversed(list(pairwise(route))):
        hand[u] = opening.near[u].tolist().index(v)
    for u in (G, H, C):
        hand[u] = opening.near[u].tolist().index(L)
    hand[L] = 0
    cold = Settlement(replace(opening, stock=stock, hand=hand)).advance()
    grants = (
        {route[0]: 1}
        if source in ROUTES
        else {
            "direct-G": {G: 1},
            "dark": {},
            "direct-H": {H: 1},
            "direct-both": {G: 1, H: 1},
        }[source]
    )
    if matched and source in ROUTES:
        grants[4682] = 1
    loaded = reserve(cold, grants)
    advance_reserved(loaded, grants)
    assert loaded.settled
    return loaded, grants


def run(order, source, gated, delay, roster, matched=False):
    loaded, grants = initial(order, source, matched)
    clock_budget = 3 * (3 + delay)
    bank = reserve(loaded, {L: 4, C: clock_budget})
    view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
    ends = np.zeros_like(bank.credit)

    def capture():
        frames = {}
        for u in map(int, np.flatnonzero(bank.credit + bank.debit > ends)):
            frames[str(u)] = bank.words(u)[ends[u] :].tobytes().hex()
            ends[u] = bank.credit[u] + bank.debit[u]
            roster[str(u)] = (bank.near[u].tolist(), bank.priority[u].tolist())
        return frames

    def requests(u, n, optional=False):
        station = ctypes.c_int32(u)
        for _ in range(n):
            code = native().mounted(
                ctypes.byref(view),
                bank.a.sink,
                bank.a.bea,
                bank.front.shape[1],
                ctypes.byref(station),
                1,
            )
            if optional and code == 8:
                return
            assert code == 0, (source, u, code)

    def ticks(count):
        if count:
            advance_reserved(bank, {C: 3 * count}, limit=0)
            requests(C, 3 * count)

    frames = {"flight": capture()}
    advance_reserved(bank, {L: 1}, limit=0)
    requests(L, 1)
    frames["question1"] = capture()
    requests(G, 1, optional=True)
    frames["answer1"] = capture()
    if not gated:
        requests(L, 1, optional=True)
    frames["relay"] = capture()
    ticks(3)
    frames["clock"] = capture()
    advance_reserved(bank, {L: 3}, limit=0)
    requests(L, 3)
    frames["questions2"] = capture()
    ticks(delay)
    frames["wait"] = capture()
    requests(H, 1, optional=True)
    frames["answer2"] = capture()
    if matched:
        requests(H, 1, optional=True)
        frames["extraTask"] = capture()
    return dict(sourceGrants=grants, frames=frames)


def collect(matched=False):
    data = {}
    for order in ("standard", "reversed"):
        roster, trials = {}, {}
        configs = [
            (s, gated) for s in ("A", "B", "direct-G") for gated in (False, True)
        ]
        configs += [("dark", False), ("direct-H", False), ("direct-both", True)]
        if matched:
            configs = [
                (s, gated) for s in ("A", "B", "direct-both") for gated in (False, True)
            ]
        for source, gated in configs:
            for delay in (0, 1, 3):
                trials[f"{source}/{int(gated)}/{delay}"] = run(
                    order, source, gated, delay, roster, matched
                )
        data[order] = dict(roster=roster, trials=trials)
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    cli.add_argument("--matched", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    raw = json.dumps(
        collect(args.matched), sort_keys=True, separators=(",", ":")
    ).encode()
    file = HERE / ("matched.json.gz" if args.matched else "books.json.gz")
    if args.record:
        with file.open("xb") as output:
            output.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(
        f"{36 if args.matched else 54} two-question exposures reproduced on complete Level 4."
    )
