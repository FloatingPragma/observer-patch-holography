"""Acquire the paired timing prefixes and the subsequent paid inventory interrogations."""

from dataclasses import replace
from functools import cache
from pathlib import Path
import argparse
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from calibrate import detached
from meter import fixture, geometry
from flights import LEVEL, chart, roster, working, PROTECTED
from engine import Settlement
from continuation import reserve, advance_reserved

LAYOUT = geometry()
DETACHED, TARGET = detached(LAYOUT)
ANCHOR, RECEIVER = LAYOUT[3:5]
MODES = (
    "0",
    "2",
    "4",
    "anchor",
    "second2",
    "second4",
    "separate",
    "pilots",
    "direct1",
    "direct2",
)


@cache
def setup(wide, priority):
    base, loc, ring = fixture(LAYOUT, wide, priority)
    hand, stock = base.hand.copy(), base.stock.copy()
    assert stock[loc(DETACHED)] == stock[loc(TARGET)] == stock[loc(RECEIVER)] == 0
    stock[loc(DETACHED)] = 1
    hand[loc(DETACHED)] = chart(DETACHED).index(TARGET)
    mesh = replace(base, hand=hand, stock=stock)
    parked = {2 * mesh.names[i // 2] + int(i) % 2 for i in np.flatnonzero(stock)}
    covered = set(parked)
    for _ in range(4):
        covered |= {v for u in covered for v in chart(u) if working(LEVEL, v // 2)}
    query = sorted(covered - parked)
    assert all(mesh.active[loc(u)] and stock[loc(u)] == 0 for u in query)
    assert {TARGET, RECEIVER} <= set(query)
    return mesh, loc, ring, parked, query


def dose(mode, ring):
    _, sign, j, a, b, *_ = LAYOUT
    second = {i: 2 * ring[(j - sign * i) % 5] for i in (0, 2, 4)}
    if mode in ("0", "2", "4"):
        return [a, second[int(mode)]]
    if mode.startswith("second"):
        return [second[int(mode[-1])]]
    return {
        "anchor": [a],
        "separate": [a, DETACHED],
        "pilots": [],
        "direct1": [b],
        "direct2": [b, TARGET],
    }[mode]


def recent(bank, previous, rosters):
    count = bank.debit + bank.credit
    frame = {}
    for i in map(int, np.flatnonzero(count != previous)):
        u = 2 * bank.a.names[i // 2] + i % 2
        words = bank.words(i)[int(previous[i]) :].tobytes()
        for b in words:
            side = b % 8
            if side < 3 and bank.near[i, side] == bank.a.sink:
                v = chart(u)[side] // 2
                assert not working(LEVEL, v) and v not in PROTECTED, (
                    "False truncation debit"
                )
        if str(u) not in rosters:
            rosters[str(u)] = roster(bank.a, u)
        frame[str(u)] = words.hex()
    return frame


def launch(ring, short, pilots, mode):
    starts = dose(mode, ring)
    if pilots:
        starts += [path[2 if short else 0] for path in LAYOUT[-2:]]
    return starts


def fly(mesh, loc, starts, rosters):
    stock = mesh.stock.copy()
    for u in starts:
        stock[loc(u)] += 1
    bank = Settlement(replace(mesh, stock=stock))
    frames = []
    while not bank.settled:
        previous = bank.credit + bank.debit
        bank.advance(limit=1)
        frames.append(recent(bank, previous, rosters))
    return bank, frames


def interrogate(bank, loc, query, rosters):
    cut = bank.credit + bank.debit
    queried = [loc(u) for u in query]
    probe = reserve(bank, queried)
    advance_reserved(probe, queried)
    assert probe.settled and all(probe.stock[i] == 1 for i in queried)
    return recent(probe, cut, rosters)


def run(wide, priority, short, pilots, mode, rosters):
    mesh, loc, ring, _, query = setup(wide, priority)
    starts = launch(ring, short, pilots, mode)
    bank, frames = fly(mesh, loc, starts, rosters)
    return dict(
        grants=starts, flight=frames, query=interrogate(bank, loc, query, rosters)
    )


def record_all():
    trials = {}
    rosters = {}
    specimen = setup(13, 0)
    for wide in (13, 15):
        local_rosters = {}
        for priority in (0, 1):
            local_rosters[priority] = {}
            assert setup(wide, priority)[3:] == specimen[3:]
            for short in (0, 1):
                for pilots in (0, 1):
                    for mode in MODES:
                        key = f"{priority}/{short}/{pilots}/{mode}"
                        trial = run(
                            wide, priority, short, pilots, mode, local_rosters[priority]
                        )
                        if wide == 13:
                            trials[key] = trial
                        else:
                            assert trial == trials[key]
        if wide == 13:
            rosters = local_rosters
        else:
            assert rosters == local_rosters
    return dict(
        parked=sorted(specimen[3]),
        query=specimen[4],
        rosters=rosters,
        receiver=RECEIVER,
        detached=[DETACHED, TARGET],
        trials=trials,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = json.dumps(record_all(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == data
    print("Verified 80 full flights and postclearance interrogations on both collars.")
