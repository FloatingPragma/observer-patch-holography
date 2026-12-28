"""Acquire the three observers' local settings and repeat tests on continuing banks."""

import argparse
from dataclasses import replace
import gzip
from itertools import permutations, product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parents[1] / "confinement/junction/acquire.py"))
SERVICE = LAB["LAB"]
OBS = (5, 9, 13)
PERMS = tuple(permutations(range(3)))
SETTINGS = tuple(product(range(2), repeat=3))


def key(values):
    return "".join(map(str, values))


def cut(bank):
    return bank.credit + bank.debit


def prepare_blank(reverse):
    a = SERVICE["prepare"](0, seed=1879, placement=1, stock=1, reverse_priority=reverse)
    ports = SERVICE["station_map"](a)
    emitters = [sorted(ports[o]) for o in OBS]
    occupied = [u for group in emitters for u in group]
    assert len(set(occupied)) == 9 and all(38 not in ports[u] for u in occupied)
    hands = a.hand.copy()
    stocks = SERVICE["np"].zeros_like(a.stock)
    for obs, group in zip(OBS, emitters):
        for u in group:
            hands[u] = ports[u].index(obs)
            stocks[u] = 1
    bank = SERVICE["Settlement"](replace(a, stock=stocks, hand=hands, mask=a.mask * 0))
    bank.advance()
    assert not cut(bank).any()
    return bank, emitters, ports, a.priority[:38].tolist()


def enroll(blank, emitters, z, f, reverse):
    turns = {
        u: (-slot) % 3
        for i, group in enumerate(emitters)
        for u, slot in zip(group[:2], (z[i], f[i]))
    }
    active = LAB["funded"](blank, turns)
    for u in sorted(turns, reverse=reverse):
        SERVICE["pay"](active, u, turns[u])
    return active


def scan(parent, emitters, settings, reverse, indices=(0, 1, 2)):
    # Independent named senders operate in disjoint receiver neighbourhoods.
    observers = [OBS[i] for i in indices]
    funding = {o: 2 for o in observers}
    for i in indices:
        group, choice = emitters[i], settings[i]
        funding[group[choice]] = 3
        funding[group[2]] = 9
    active = SERVICE["reserve"](parent, funding)
    SERVICE["admit"](active, {**funding, **dict.fromkeys(observers, 1)}, limit=0)
    before = cut(active)
    for _ in range(3):
        for i in reversed(indices) if reverse else indices:
            group = emitters[i]
            SERVICE["pay"](active, group[settings[i]])
            SERVICE["pay"](active, group[2], 3)
    after = cut(active)
    SERVICE["admit"](active, dict.fromkeys(observers, 1), limit=0)
    marks = [[int(before[o]), int(after[o])] for o in observers]
    assert all(
        active.funding_log[o, x][-1] == 1
        for o, cuts in zip(observers, marks)
        for x in cuts
    )
    return active, {"books": SERVICE["records"](active, before), "marks": marks}


def acquire(reverse):
    blank, groups, ports, priority = prepare_blank(reverse)
    cases = {}
    for z, f in product(PERMS, repeat=2):
        bank = enroll(blank, groups, z, f, reverse)
        windows = {}
        for settings in SETTINGS:
            trial, window = scan(bank, groups, settings, reverse)
            windows[key(settings)] = window
            if settings == (0, 0, 0):
                after, middle = scan(trial, groups, (1, 1, 1), reverse)
                _, last = scan(after, groups, (0, 0, 0), reverse)
                repeat = [middle, last]
        altered = enroll(blank, groups, (z[0], z[1], z[1]), f, reverse)
        _, control = scan(altered, groups, (0, 0, 0), reverse)
        cases[key(z) + "/" + key(f)] = {
            "prep": SERVICE["records"](bank, cut(blank)),
            "settings": windows,
            "repeat": repeat,
            "control": control,
            "controlPrep": SERVICE["records"](altered, cut(blank)),
        }
    return {
        "doors": ports,
        "priority": priority,
        "receivers": OBS,
        "emitters": groups,
        "cases": cases,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    data = {k: acquire(k == "reversed") for k in ("ordinary", "reversed")}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Reproduced 576 measurement-choice panels, 144 continuing windows and 72 changed-source controls."
    )
