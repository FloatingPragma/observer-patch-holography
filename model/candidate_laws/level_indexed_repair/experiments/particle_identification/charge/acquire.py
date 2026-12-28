"""Collect Level 202 receipts for the local three-valued reading and the common flight."""

from dataclasses import replace
from functools import cache
from itertools import product
from pathlib import Path
import argparse
import gzip
import json

import numpy as np
from ternary import geometry, physical

HERE = Path(__file__).resolve().parent
Q, SITES, DRAINS = geometry()
ZERO, PLUS, MINUS = 32670748, 32676866, 33358336
COMMON = (
    32670726,
    32670723,
    32670744,
    32670733,
    33358354,
    33358359,
    33358356,
    33358451,
    33358460,
    33358437,
    33358346,
    33358363,
)
RECEIVER, PAYEE = COMMON[-1], 33358366
PATHS = (
    (ZERO, 32670725, *COMMON),
    (PLUS, 32670725, *COMMON),
    (MINUS, 32670721, *COMMON),
)
MENU = {
    "blank": [],
    "local": [[RECEIVER]],
    "neutral": [[ZERO]],
    "plus": [[PLUS]],
    "minus": [[MINUS]],
    "opposite": [[PLUS, MINUS]],
    "serial": [[PLUS], [MINUS]],
    "reverse": [[MINUS], [PLUS]],
    "double": [[PLUS, PLUS]],
    "triple": [[PLUS] * 3],
    "other": [[MINUS] * 2],
    "mixed": [[PLUS, MINUS, ZERO, MINUS]],
    "marked": [[PLUS]],
}
COMMON_DOSE = [32670725, 32670721, 32670723, 32670725, 32670721, 32670723]
assert all(Q.get(u, 0) == 0 for u in COMMON_DOSE)


@cache
def assemble(width, reverse, marked, rotated=False):
    parked = SITES | {u for path in PATHS for u in path[:-1]}
    assert not parked.intersection({RECEIVER, PAYEE})
    cover = set(parked)
    for _ in range(width):
        cover |= {v for u in cover for v in physical.chart(u)}
    mesh = physical.native_map(cover)
    ids = {2 * h + b: 2 * i + b for i, h in enumerate(mesh.names) for b in range(2)}
    stock = np.zeros_like(mesh.stock)
    hand = mesh.hand.copy()
    mask = mesh.mask.copy()
    for u in sorted(parked):
        stock[ids[u]] = 1
        hand[ids[u]] = (u // 8 + u) % 3
        if rotated and u in Q:
            hand[ids[u]] = (hand[ids[u]] + int(rotated)) % 3
    for path in PATHS:
        for u, v in zip(path, (*path[1:], PAYEE)):
            hand[ids[u]] = physical.chart(u).index(v)
    if marked:
        mask[ids[PLUS]] = 1
    priority = mesh.priority if reverse else np.sort(mesh.near, axis=1).astype(np.int32)
    if not reverse:
        priority[priority == mesh.sink] = -1
    return (
        replace(mesh, stock=stock, hand=hand, mask=mask, priority=priority),
        ids,
        parked,
    )


def measure(base, ids, grants, roster):
    indices = [ids[u] for u in grants]
    bank = physical.reserve(base, indices)
    physical.advance_reserved(bank, indices)
    start = base.credit + base.debit
    books = {}
    for index in map(int, np.flatnonzero(bank.credit + bank.debit != start)):
        mesh = bank.a
        u = 2 * mesh.names[index // 2] + index % 2
        doors = physical.chart(u)
        incoming = tuple(
            2 * mesh.names[i // 2] + int(i) % 2 for i in mesh.priority[index] if i >= 0
        )
        assert set(incoming) == {v for v in doors if not physical.drain(v // 2)}
        words = bank.words(index)[int(start[index]) :].tobytes()
        for w in words:
            side = w % 8
            if side < 3:
                v = doors[side]
                if physical.drain(v // 2):
                    assert mesh.near[index, side] == mesh.sink
                else:
                    assert mesh.near[index, side] == ids[v]
        assert roster.setdefault(u, (doors, incoming)) == (doors, incoming)
        books[u] = words.hex()
    assert bank.settled
    return bank, dict(grants=grants, books=books)


def exposures(width, rotated=False, ladder=False):
    results = {}
    rosters = [{}, {}]
    modes = (
        {k: MENU[k] for k in ("blank", "neutral", "plus", "minus")} if rotated else MENU
    )
    if ladder:
        modes = {"blank": []}
        for name, source in (("neutral", ZERO), ("plus", PLUS), ("minus", MINUS)):
            for count in range(13, 17) if ladder == "more" else range(1, 13):
                modes[f"{name}/{count}"] = [[source] * count]
    for reverse, disturbed, mode in product((0, 1), (0, 1), modes):
        mesh, ids, parked = assemble(width, reverse, mode == "marked", rotated)
        roster = rosters[reverse]
        bank = physical.Settlement(mesh).advance()
        stages = []
        for grants in modes[mode]:
            bank, step = measure(bank, ids, grants, roster)
            stages.append(step)
        bank, task = measure(bank, ids, [RECEIVER], roster)
        if disturbed:
            bank, noise = measure(bank, ids, COMMON_DOSE, roster)
        else:
            noise = None
        _, probe = measure(bank, ids, sorted(SITES), roster)
        results[f"{reverse}/{disturbed}/{mode}"] = dict(
            stages=stages, task=task, noise=noise, probe=probe
        )
    return dict(
        paths=PATHS,
        payee=PAYEE,
        parked=sorted(parked),
        rosters=rosters,
        cases=results,
        sites=sorted(SITES),
        outlets=sorted(DRAINS),
        support=sorted(Q),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    for filename, rotated, ladder in (
        ("books.json.gz", False, False),
        ("held.json.gz", True, False),
        ("doses.json.gz", True, True),
        ("more.json.gz", True, "more"),
        ("shifted.json.gz", 2, True),
    ):
        data = exposures(7, rotated, ladder)
        assert data == exposures(10, rotated, ladder)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        out = HERE / filename
        if args.record and not out.exists():
            out.write_bytes(gzip.compress(raw, mtime=0))
        assert gzip.decompress(out.read_bytes()) == raw
        print(len(data["cases"]), "matching experiments across two collars.")
