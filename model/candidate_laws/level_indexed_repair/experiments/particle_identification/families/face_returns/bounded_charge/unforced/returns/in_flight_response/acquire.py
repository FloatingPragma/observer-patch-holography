"""Apply measured currents to matched occupied/parked copies of a natural arrival."""

from copy import deepcopy
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "acquire.py"))
WORK, CORE, R = (PARENT[key] for key in ("WORK", "CORE", "READER"))
U, V, P, BALLAST = 3046, 2875, 3225, 2388


def check_pair(pair):
    parked, retained = pair
    delta = retained.stock - parked.stock
    assert np.flatnonzero(delta).tolist() == [U, parked.a.sink]
    assert (delta[U], delta[-1]) == (1, -1)
    for key in ("credit", "debit", "hand", "sent", "mask", "page", "progress"):
        assert np.array_equal(getattr(parked, key), getattr(retained, key)), key


def full_half(bank, seen):
    debit, credit = bank.debit.copy(), bank.credit.copy()
    before = debit + credit
    bank.advance(limit=1)
    touched = np.flatnonzero(bank.credit + bank.debit != before)
    world = {}
    for k in map(int, touched):
        world[k] = [
            int(debit[k]),
            int(credit[k]),
            bank.words(k)[before[k] :].tobytes().hex(),
        ]
        seen.add(k)
    return world


def exposure(parent, polarity, steer, ids, seen, onward=False):
    turns = 1 - polarity
    pair = [deepcopy(parent), deepcopy(parent)]
    for bank in pair:
        for h in (P, V):
            assert bank.stock[h] == 1
            bank.stock[h] -= 1
            bank.stock[-1] += 1
    pair[0].stock[U] -= 1
    pair[0].stock[-1] += 1
    check_pair(pair)
    output = []
    grants = [
        {U: 3 - turns, V: 3 * turns, BALLAST: 4 - 2 * turns},
        {U: 1, V: 2} if steer else {BALLAST: 3},
    ]
    sequences = [[U] + [V] * (3 * turns) + [U, U], [U, V, V, V, U] if steer else []]
    for budget, calls in zip(grants, sequences, strict=True):
        for bank in pair:
            CORE.advance_reserved(bank, budget, limit=0)
        check_pair(pair)
        tickets = []
        for site in calls:
            a, b = (WORK["pay"](bank, site) for bank in pair)
            assert a == b and a is not None
            check_pair(pair)
            tickets.append(a)
        output.append(dict(grants=budget, tickets=tickets))
    assert [pair[0].stock[k] for k in (P, U, V)] == [1, 1, 1]
    assert int(pair[0].progress[0]) % 2 == U % 2
    branches = {}
    for kind, bank in zip(("parked", "retained"), pair, strict=True):
        if onward:
            scans = {}
            for side in ["normal", "intervene"] if polarity else ["normal"]:
                free = deepcopy(bank)
                change = 0
                if side == "intervene" and polarity == 1:
                    change = 1
                    CORE.advance_reserved(free, [2708], limit=0)
                elif side == "intervene":
                    change = 1 - int(free.stock[2708])
                    assert change < 0
                    free.stock[2708] += change
                    free.stock[-1] -= change
                scans[side] = dict(
                    change=change, halves=[full_half(free, seen) for _ in range(2)]
                )
            branches[kind] = scans
            continue
        free = deepcopy(bank)
        world = full_half(free, seen)
        measured = [WORK["pay"](bank, k) for k in (U, P, V)]
        branches[kind] = dict(free=world, offers=measured)
    for stage in output:
        for row in stage["tickets"]:
            seen.update(ids[label] for label in row[:2])
    for branch in [] if onward else branches.values():
        for row in branch["offers"]:
            if row:
                seen.update(ids[label] for label in row[:2])
    return dict(stages=output, branches=branches)


def run(onward=False):
    entry = R["load"](R["UN"] / "seeds202.json.gz")["1480"]
    op = WORK["prepare"](202, seed=1480)
    names = [WORK["name"](op, i) for i in range(op.sink)]
    ids = {name: i for i, name in enumerate(names)}
    budget = {U: 5, V: 9, BALLAST: 10}
    if onward:
        budget[2708] = 1
    bank = CORE.reserve(WORK["Settlement"](op), budget)
    bank.advance(limit=entry["firstCut"])
    for ticket in entry["lastWalk"][:253]:
        u, v = (ids[label] for label in ticket[:2])
        prior = int(bank.debit[u])
        while bank.debit[u] == prior:
            bank.advance(limit=1)
        assert ticket[2:] == [
            int(bank.words(u)[-1]),
            int(bank.words(v)[-1]),
            int(bank.debit[u]),
            int(bank.credit[v]),
        ]
    assert (u, v, int(bank.credit[v])) == (P, U, 808)
    assert np.flatnonzero(bank.stock[:-1] > 1).tolist() == [U]
    seen = {U, V, P, BALLAST}
    runs = {}
    for sign in (-1, 0, 1):
        for steer in (0,) if onward else (0, 1):
            runs[f"{sign}/{steer}"] = exposure(bank, sign, steer, ids, seen, onward)
    sites = {
        k: [names[k], op.near[k].tolist(), op.priority[k].tolist()]
        for k in sorted(seen)
    }
    return dict(gate=ticket, sites=sites, runs=runs)


if __name__ == "__main__":
    args = set(sys.argv[1:])
    assert __debug__ and args <= {"--record", "--onward"}
    onward = "--onward" in args
    raw = json.dumps(run(onward), separators=(",", ":"), sort_keys=True).encode()
    path = HERE / ("onward.json.gz" if onward else "books.json.gz")
    if "--record" in args and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Native source and control enrollments reproduced.")
