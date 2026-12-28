"""Acquire the original two-turn experiment with one independently funded side contact."""

import argparse
from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import acquire as turns
from inventory import SUPPORT


PILOT = (33363969, 33363974, 33363971)
DIVERSION = 33360900
SCHEDULES = ("science", "pilotFirst", "joint", "scienceFirst")


def opening(width, priority, contact, reporters):
    bank, ids = turns.opening(width, priority, False, set(reporters) | set(PILOT))
    hand = bank.a.hand.copy()
    target = turns.TASKS[0] if contact else DIVERSION
    for start, end in zip(PILOT, (*PILOT[1:], target)):
        side = turns.sphere.chart(start).index(end)
        assert bank.a.near[ids[start], side] == ids[end]
        hand[ids[start]] = side
    assert 33358336 in turns.sphere.chart(PILOT[0])
    assert bank.a.stock[ids[DIVERSION]] == 0
    return turns.sphere.Settlement(replace(bank.a, hand=hand)).advance(), ids


def acquire(width):
    reporters = sorted(set(SUPPORT) | {
        v for u in SUPPORT for v in turns.sphere.chart(u) if not turns.sphere.drain(v // 2)
    })
    assert len(reporters) == 85
    rosters, exposures = [{}, {}], []
    for priority, contact in product((0, 1), repeat=2):
        base, ids = opening(width, priority, contact, reporters)
        roster = rosters[priority]
        for right, bystanders in product((0, 1), ((0, 0), (1, 0), (1, 1))):
            x, y = bystanders
            setup = [turns.ARMS[0][1], turns.FORKS[1] if right else turns.TASKS[0],
                     turns.PAYERS[0][x], turns.PAYERS[1][y]]
            ready, setup_books = turns.stage(base, ids, setup, roster)
            trials = [("blank", None, [[]]), ("pilot", None, [[PILOT[0]]])]
            trials.extend((f"task{n}", None, [[u]]) for n, u in enumerate(turns.TASKS))
            for source, _ in turns.SOURCES:
                schedules = ([[source]], [[PILOT[0]], [source]], [[PILOT[0], source]],
                             [[source], [PILOT[0]]])
                trials.extend((mode, source, phases) for mode, phases in zip(SCHEDULES, schedules))
            for mode, source, phases in trials:
                bank = ready
                science = []
                for grants in phases:
                    bank, words = turns.stage(bank, ids, grants, roster)
                    science.append(words)
                closed, closing = turns.stage(bank, ids, turns.CLOSERS, roster)
                assert all(closed.stock[ids[u]] == 1 for u in reporters)
                _, probe = turns.stage(closed, ids, reporters, roster)
                exposures.append(dict(
                    priority=priority, contact=contact, right=right, bystanders=bystanders,
                    mode=mode, source=source, setup=setup_books, science=science,
                    closing=closing, probe=probe,
                ))
    return dict(rosters=rosters, reporters=reporters, support=SUPPORT, exposures=exposures)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = acquire(7)
    assert data == acquire(10)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if args.record and not target.exists():
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(f"{len(data['exposures'])} exposures match on both collars.")
