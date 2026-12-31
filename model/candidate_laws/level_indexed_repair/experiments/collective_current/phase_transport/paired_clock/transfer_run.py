"""Settle the seven-switch preparations. Preserve the raw local books."""

import argparse
from collections import Counter
from dataclasses import replace
from functools import cache
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "opening_chart.py"))
FILE = HERE / "transfer.json.gz"
TEST = HERE / "transfer_test.json.gz"
TURN = HERE / "transfer_turn.json.gz"
TURN_TEST = HERE / "transfer_turn_test.json.gz"
READER = (-1, -4)
WITNESS = (-2, -4)
TABLE = (
    ((1, 2), (1, 1), (1, 1), (2, 2), (1, 1), (2, 2), (0, 1), (0, 2)),
    ((2, 1), (2, 1), (1, 2), (1, 2), (2, 1), (1, 2), (2, 1), (1, 2)),
)
INPUTS = ((-1, -2), (0, -3))
DRIVE = ((-4, 1), (-3, 0), (2, 1), (6, 3), (7, 2))
S = (0, -2)
GATES = ((5, 2), (2, 2), (-1, 2), (-4, 2), (-7, 2))
ANCHORS = ((-4, 1), (0, 0), (-1, 1), (-3, 0), (-2, 2))
STOP = 38


def first(t, x):
    h, n = TABLE[t % 2][x[1] % 8]
    return (h, n) if t % 4 < 2 else ((h+n) % 3, 3-n)


def send(t, x, j):
    h, _ = first(t, x)
    return LAB["add"](x, LAB["STEPS"][(h+j) % 3], 1-2*(t % 2))


def frames(q, stop):
    """Integer calculation. Only the first three frames enter the opening."""
    values = (1, 1, -1, -1, -1, 2, 1)
    pattern = Counter({x: values[i] for i, x in enumerate(INPUTS + DRIVE) if q & (1 << i)})
    states = {-10: pattern}
    for t in range(-10, stop):
        following = Counter()
        for x, b in states[t].items():
            _, n = first(t, x)
            assert 0 <= n+b <= 3
            for j in range(min(n, n+b), max(n, n+b)):
                following[send(t, x, j)] += 1 if b > 0 else -1
        states[t+1] = Counter({x: b for x, b in following.items() if b})
    return states


def trials(test=False, turn=False):
    if turn:
        for level, q in product((5, 202), range(128)):
            if test:
                yield level, 2, True, q, 0, False
            elif q % 4 in (1, 2):
                yield level, 0, False, q, 0, False
        return
    controls = (0, 1, 2, 3, 28, 31, 96, 99, 124, 125, 126, 127)
    if test:
        for level, q in product((5, 202), range(128)):
            if q not in controls:
                yield level, 1, True, q, 0, False
        return
    for level in (5, 202):
        for rotation, descending in product(range(3), (False, True)):
            cases = range(128) if not rotation and not descending else controls
            for q in cases:
                yield level, rotation, descending, q, 0, False
        # Preserve the exploratory translations and the shorter 202 preparation.
        for anchor, rotation in product(range(int(level == 5), len(ANCHORS)), range(3)):
            yield level, rotation, False, 127, anchor, level == 202


@cache
def chart(level, rotation, radius):
    if level == 5 or radius == 26:
        disc, xy, offset = LAB["chart"](level, rotation, level == 202)
        assert disc.radius == radius
        return disc.distance, xy, offset
    region = LAB["discs"]["region"]
    near = LAB["discs"]["near"]
    home = 32590
    distance = region["region"](home, radius)
    assert min(distance) > 3 and not region["grid"]["protected"](202).intersection(distance)
    xy, offset = {home: (0, 0)}, {home: rotation}
    for h, d in sorted(distance.items(), key=lambda item: item[1]):
        if d == radius:
            continue
        for j, v in enumerate(near(h)):
            i = (offset[h]+j) % 3
            z = LAB["add"](xy[h], LAB["STEPS"][i], 1-2*(d % 2))
            assert xy.setdefault(v, z) == z
            turn = (i-near(v).index(h)) % 3
            assert offset.setdefault(v, turn) == turn
    assert len(set(xy.values())) == len(distance)
    return distance, xy, offset


def radius(level, short, reverse):
    if level == 5:
        return 15
    if short:
        return 26
    return 58 if reverse else 54


@cache
def placement(level, rotation, anchor, width):
    distance, xy, offset = chart(level, rotation, width)
    sites = {LAB["add"](z, ANCHORS[anchor]): h for h, z in xy.items()}
    for x in (S, *GATES, *DRIVE):
        assert distance[sites[x]] <= 14
    keep = sorted(x for x, h in sites.items() if distance[h] <= 11 or x in DRIVE)
    return sites, keep, distance, offset


def capture(mirror, design, reverse, turn=False):
    from engine import Settlement, VERSION

    assert VERSION == "level_indexed_repair/0.1"
    level, rot, desc, q, anchor, short = design
    width = radius(level, short, reverse)
    sites, keep, distance, offset = placement(level, rot, anchor, width)
    if level == 5 or short:
        a, index = mirror["template"](level, reverse)
    else:
        a = mirror["window"](width)
        index = {h: i for i, h in enumerate(a.names)}
    hand, stock = a.hand.copy(), a.stock.copy()
    priority = a.priority.copy()
    if desc:
        priority.sort(axis=1)
        priority = priority[:, ::-1].copy()
    f = frames(q, -8)
    ids = {}
    for x, h in sites.items():
        parity = distance[h] % 2
        u = 2*index[h]+parity
        if not a.active[u]:
            assert h % 257 == 139 and distance[h] > 26
            continue
        ids[x] = u
        assert stock[u] == 1 and not a.mask[u]
        side, n = first(parity, x)
        old = f[-10+parity][x]
        hand[u] = (side+old-offset[h]) % 3
        if not parity:
            stock[u] += n+f[-8][x]-old
            assert 1 <= stock[u] <= 4
    assert all(set(state) <= ids.keys() for state in f.values())
    assert stock.sum() == a.stock.sum()+sum(first(0, x)[1] for x in ids if sum(x) % 3 == 0)
    if turn:
        assert WITNESS in keep
        hand[ids[READER]] = (hand[ids[READER]]+1) % 3
    bank = Settlement(replace(a, stock=stock, hand=hand, priority=priority))
    bank.advance(limit=STOP, reverse=reverse)
    assert not bank.settled
    words = [bank.words(ids[x]).tobytes() for x in keep]
    bank.advance(reverse=reverse)
    assert bank.settled
    for x, word in zip(keep, words, strict=True):
        assert bank.words(ids[x]).tobytes().startswith(word)
    return bank.fingerprint(), [w.hex() for w in words]


def acquire(test, turn=False):
    sys.path.insert(0, str(HERE.parents[3]))
    mirror = run_path(str(LAB["legacy"] / "mirror_run.py"))
    for design in trials(test, turn):
        inner, books = capture(mirror, design, False, turn)
        outer, second = capture(mirror, design, True, turn)
        if design[0] == 5:
            assert inner == outer
        if not design[-1]:
            assert books == second
        yield design, inner, outer, books, second if books != second else []


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create the archive once")
    parser.add_argument("--test", action="store_true", help="use the later detector panel")
    parser.add_argument("--turn", action="store_true", help="advance one local hand")
    args = parser.parse_args()
    archive = ((FILE, TEST), (TURN, TURN_TEST))[args.turn][args.test]
    raw = json.dumps(list(acquire(args.test, args.turn)), separators=(",", ":")).encode()
    if args.record:
        with archive.open("xb") as target:
            target.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print(sha256(raw).hexdigest(), archive.stat().st_size)
