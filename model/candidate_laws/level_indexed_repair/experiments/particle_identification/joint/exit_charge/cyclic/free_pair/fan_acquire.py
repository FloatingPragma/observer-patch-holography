"""Run the six-exit challenge on complete spheres and two exact collars."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire import Settlement, collar, contacts, prepare
from fan import ANCHORS, mount, trials


def setup(level, width, anchors):
    if level == 202:
        near = contacts
    else:
        mesh = prepare(level, stock=1)
        table = mesh.near.tolist()

        def near(u):
            return [v if v != mesh.sink else None for v in table[u]]

    labs = [mount(near, *anchor) for anchor in anchors]
    sites = sorted(u for src, hands, _, ends in labs for u in (*src, *hands, *ends))
    assert len(set(u // 2 for u in sites)) == len(sites)
    if level == 202:
        mesh, loc = collar(dict(enumerate(sites)), width)
    else:
        def loc(u):
            return u

    roster = {str(u): near(u) for u in sites}
    ids = [loc(u) for u in sites]
    for u, i in zip(sites, ids):
        assert mesh.near[i].tolist() == [
            mesh.sink if v is None else loc(v) for v in near(u)
        ]
    blank = np.zeros_like(mesh.mask)
    hand = np.zeros_like(mesh.hand)
    stock = mesh.stock.copy()
    for src, hands, _, ends in labs:
        stock[[loc(u) for u in ends]] = 0
        for u, v in hands.items():
            hand[loc(u)] = near(u).index(v)

    mesh = replace(mesh, stock=stock, hand=hand, mask=blank)
    return mesh, loc, labs, roster


def collect(level, width=1):
    mesh, loc, labs, roster = setup(level, width, ANCHORS[level])
    ids = [loc(u) for u in sorted(map(int, roster))]

    def serve(assignment, priority):
        # The native service copies the opening. Only the six-worker rows
        # and their grants vary between releases.
        for (src, _, _, _), (digits, extra) in zip(labs, assignment, strict=True):
            for i, u in enumerate(src):
                mesh.hand[loc(u)] = (roster[str(u)].index(src[i-1]) + int(digits[i])) % 3
                mesh.stock[loc(u)] = 2 if extra < 0 else (5, 1, 2, 2, 2, 1)[(i-extra) % 6]
        opening = replace(mesh, priority=priority)
        bank = Settlement(opening).advance()
        assert bank.settled and not bank.stock[mesh.sink]
        cells = [bank.words(i).tobytes().hex() for i in ids]
        assert sum(map(len, cells)) == 4 * int(bank.debit.sum())
        return cells

    cases = {}
    reverse = np.sort(mesh.priority, axis=1)[:, ::-1].copy()
    for tag, rows in trials(level):
        cases[tag] = []
        for priority in (mesh.priority, reverse):
            # Store a constant station column once, with every varying byte intact.
            columns = zip(*(serve(row, priority) for row in rows), strict=True)
            cases[tag].append([col[0] if len(set(col)) == 1 else list(col) for col in columns])
        print(level, width, tag, len(rows), flush=True)
    return dict(roster=roster, cases=cases)


def run(record):
    data = {str(level): collect(level) for level in ANCHORS}
    assert collect(202, 2) == data["202"]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "fan.json.gz"
    if record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Every column matches across the full panel, including both Level 202 collars.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    run(bool(sys.argv[1:]))
