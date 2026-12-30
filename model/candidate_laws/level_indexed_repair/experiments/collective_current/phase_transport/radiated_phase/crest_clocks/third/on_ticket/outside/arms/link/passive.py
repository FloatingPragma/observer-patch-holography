"""An autonomous opening. No paid repeaters, waits or collection on the two paths."""

from dataclasses import replace
from itertools import pairwise, product
import json
import lzma
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
MODEL, chart = LAB["MODEL"], LAB["chart"]
LENGTHS = (387, 389, 395)


def detour(start, end, used):
    """Replace two edges by the other four around a six-cycle."""
    for a in chart(start):
        if a in used:
            continue
        for b in chart(a):
            if b in used:
                continue
            for c in chart(b):
                if c in used or c == a or end not in chart(c):
                    continue
                if not any(MODEL["drain"](v//2) for v in (a, b, c)):
                    return a, b, c
    return ()


def extend(short, length, used):
    second = [short[0]]
    i, remaining = 0, length - len(short)
    while i + 1 < len(short):
        if remaining and 30 <= i < len(short)-4:
            turn = detour(short[i], short[i+2], used)
            if turn:
                second.extend(turn)
                used.update(turn)
                i += 1
                remaining -= 2
        i += 1
        second.append(short[i])
    assert not remaining
    return tuple(second)


def lines(length, resident):
    short, first = LAB["lines"](True)
    used = {*short, *first, *LAB["SOURCE"], *LAB["guide_sites"](), 63201}
    second = extend(short, length, used)
    if resident:
        first = extend(first, length + 6, used)
    return first, second


def acquire(branches, name, swap, width, reverse, resident):
    stations = {1945, 1950, 63201, *LAB["SOURCE"]}.union(*branches)
    for _ in range(width):
        stations |= {v for u in stations for v in chart(u)}
    mesh = MODEL["native_map"](stations)
    loc = {2*h + k: 2*i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
    stock, hand = np.zeros_like(mesh.stock), np.zeros_like(mesh.hand)
    priority = np.sort(np.where(mesh.priority < 0, mesh.sink, mesh.priority), axis=1)
    priority[priority == mesh.sink] = -1
    if swap:
        priority[loc[1945]] = priority[loc[1945]][::-1].copy()
    for branch in branches:
        for u, v in pairwise((*branch, 1945)):
            stock[loc[u]] = 1
            hand[loc[u]] = chart(u).index(v)
    # First 63206 pays the junction back. It then faces the long route.
    settings = LAB["source"](name) | {63201: (2, 63206), 63206: (1, 63201), 1945: (int(resident), 1950)}
    for u, (n, v) in settings.items():
        stock[loc[u]] = n
        hand[loc[u]] = chart(u).index(v)
    opening = replace(mesh, stock=stock, hand=hand, priority=priority, mask=np.zeros_like(mesh.mask))
    bank = MODEL["Settlement"](opening).advance(reverse=reverse)
    assert bank.settled and bank.stock[mesh.sink] == 0
    return LAB["GUIDE"]["pages"](bank, loc)


def replay(create, resident):
    runs = {}
    lengths = (389, 391, 393) if resident else LENGTHS
    paths = {str(n): lines(n, resident) for n in lengths}
    for length, name, swap in product(paths, ("direct", "one", "two"), (0, 1)):
        args = paths[length], name, swap
        books = acquire(*args, 2, False, resident)
        assert books == acquire(*args, 3, True, resident)
        runs[f"{length}/{name}/{swap}"] = books
    raw = json.dumps(dict(paths=paths, runs=runs), sort_keys=True, separators=(",", ":")).encode()
    file = HERE / ("resident.json.xz" if resident else "passive.json.xz")
    if create:
        with file.open("xb") as out:
            out.write(lzma.compress(raw))
    assert lzma.decompress(file.read_bytes()) == raw
    print(len(runs), "passive comparisons settle on both collars")


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--resident"}:
        raise SystemExit("Enable assertions. Use --record only for initial acquisition.")
    replay("--record" in sys.argv, "--resident" in sys.argv)
