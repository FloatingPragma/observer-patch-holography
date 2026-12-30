"""Release two unmarked units using ordinary level-indexed repair v0.1."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[3])]
from layout import mount, wire
from sphere202 import Opening, neighbours, peers
from engine import Settlement, prepare
from panel import ANCHORS, releases


def contacts(u):
    return [v if v // 2 % 257 != 139 else None for v in peers(u)]


def collar(labels, width):
    homes = {u // 2 for u in labels.values()} | {0, neighbours(0)[1]}
    for _ in range(width):
        homes |= {v for h in homes for v in neighbours(h) if v % 257 != 139}
    names = sorted(homes)
    assert all(h % 257 != 139 for h in names)
    ids = {h: i for i, h in enumerate(names)}

    def loc(u):
        return 2 * ids[u // 2] + u % 2

    sink = 2 * len(names)
    active = np.r_[np.ones(sink, bool), False]
    near = np.full((sink + 1, 3), sink, np.int32)
    for i, h in enumerate(names):
        for lane in (0, 1):
            for k, v in enumerate(peers(2 * h + lane)):
                if v // 2 in ids:
                    near[2 * i + lane, k] = loc(v)
    priority = np.sort(near, axis=1)
    priority[priority == sink] = -1
    return Opening(
        202, 1, 0, names, [], loc(2 * neighbours(0)[1] + 1), near, sink,
        active.astype(np.int32), np.zeros(sink + 1, np.int32), active,
        np.zeros(sink + 1, np.uint8), priority, None,
    ), loc


def pair_mount(level, near):
    anchor, turn, n = ANCHORS[level]
    return mount(n, near, anchor, turn)


def pair_runs(level, labels):
    for key, word, delay, present in releases(level):
        hands, src, _, ends = wire(labels, word, delay)
        yield key, hands, src, ends, present


def prepare_chart(level, width, chart):
    if level == 202:
        labels = chart(level, contacts)
        base, loc = collar(labels, width)
    else:
        base = prepare(level, stock=1)
        table = base.near.tolist()

        def near(u):
            return [v if v != base.sink else None for v in table[u]]

        labels = chart(level, near)

        def loc(u):
            return u

    inverse = {loc(u): u for u in labels.values()}
    assert len(inverse) == len(labels)
    roster = {}
    for i, u in inverse.items():
        row = base.near[i].tolist()
        if level == 202:
            physical = contacts(u)
            assert row == [base.sink if v is None else loc(v) for v in physical]
        else:
            physical = near(u)
        roster[str(u)] = physical
    reverse = np.sort(base.priority, axis=1)[:, ::-1].copy()
    return base, labels, loc, roster, reverse


def collect(level, width=1, *, chart=pair_mount, menu=pair_runs):
    base, labels, loc, roster, reverse = prepare_chart(level, width, chart)
    inverse = {loc(u): u for u in labels.values()}
    cases = {}
    for key, hands, src, ends, present in menu(level, labels):
        stock = base.stock.copy()
        stock[[loc(u) for u in ends]] = 0
        stock[[loc(u) for u in src]] += present
        hand = np.zeros_like(base.hand)
        for u, v in hands.items():
            hand[loc(u)] = roster[str(u)].index(v)
        cases[key] = []
        for priority in (base.priority, reverse):
            mesh = replace(base, hand=hand, stock=stock,
                           mask=np.zeros_like(base.mask), priority=priority)
            bank = Settlement(mesh).advance()
            assert bank.settled and bank.stock[base.sink] == 0
            books = {str(u): bank.words(i).tobytes().hex()
                     for i, u in inverse.items() if bank.credit[i] or bank.debit[i]}
            assert sum(map(len, books.values())) == 4 * int(bank.debit.sum())
            cases[key].append(books)
    return dict(roster=roster, cases=cases)


def run(record, path=HERE / "books.json.gz", **kwargs):
    data = {str(level): collect(level, **kwargs) for level in ANCHORS}
    assert collect(202, 2, **kwargs) == data["202"]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(path.name, "both priorities match on five levels and both Level 202 collars.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    run(bool(sys.argv[1:]))
