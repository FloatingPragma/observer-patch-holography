"""Forecast the six-purchase measurement from the earlier one-purchase census."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "shared.py"))
F = PARENT["F"]
SITES = F["SITES"]


def census():
    root, reader = F["REC"], F["R"]
    banks = [reader["load"](path)["2026/1"] for path in (
        root.parents[2] / "books.json.gz", root / "books.json.gz", root / "cycles.json.gz")]
    panel = banks[0]
    moves, routes = reader["transitions"](panel, banks[1])
    states, _ = reader["partition"](panel, moves)
    last = reader["chronology"](panel, banks[2], moves, routes, states)
    return panel, moves, routes, states, last


def centre_word(route, panel):
    tape = []
    for home, door in route:
        peer = panel["doors"][str(home)][door]
        if home == 0:
            tape.append(door)
        elif peer == 0:
            tape.append(3 + panel["incoming"]["0"].index(home))
    return bytes(tape)


def passive_control(panel, moves, routes, last):
    start = F["F"]["LAB"]["START"]
    for length in range(1, 6):
        seen = {}
        for donors in product(SITES, repeat=length):
            state = start
            signals = []
            for u in donors:
                route = routes[state, u][0]
                h, d = route[-1]
                signals.append((u == 0, centre_word(route, panel), d if h == 33 else None))
                state = moves[state][u]
            if h != 33:
                continue
            key = tuple(signals)
            if key in seen:
                other, old = seen[key]
                if last[old][-1] != last[state][-1]:
                    return [other, donors], [last[old], last[state]]
            else:
                seen[key] = donors, state
    raise AssertionError("No indistinguishable final mark in search domain")


def forecast():
    panel, moves, routes, states, last = census()
    full, tick_words, counts, transient = set(), Counter(), Counter(), Counter()
    for start in moves:
        t, word = start, b""
        for _ in range(6):
            word += centre_word(routes[t, 0][0], panel)
            t = moves[t][0]
        ticks = tuple(op for op in word if op >= 3)
        if start in states:
            assert t == start and len(word) == 12 and len(ticks) == 3
            third = max(i for i, op in enumerate(word) if op >= 3)
            counts[sum(op < 3 for op in word[:third])] += 1
            full.add(word[:third+1])
            tick_words[ticks] += 1
        else:
            assert t != start
            transient[len(ticks)] += 1
    return {"decoded": len(full), "sends_to_third_receipt": dict(sorted(counts.items())),
            "receipt_only_class_sizes": sorted(tick_words.values()),
            "transient_receipts": dict(sorted(transient.items())),
            "control": passive_control(panel, moves, routes, last)}


if __name__ == "__main__":
    import json
    import sys
    rendered = json.dumps(forecast(), indent=2) + "\n"
    path = HERE / "forecast.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as fh:
            fh.write(rendered)
    assert __debug__ and path.read_text() == rendered
    print(rendered)
