"""Measure all incident doors and both arms with a separate local clock at the witness."""

import argparse
from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "charge" / "loop"))
from native import ARMS, X, Y, physical

W, OPEN = 32670746, 32670741
CLOSE = (32670771, 32670774, 32670769, 32670816, 32670729, 32670734, 32670731, W)
DELAY = CLOSE[4]
INPUTS = physical.chart(X)
ROUTE_MARK = 8


def apparatus(width, source, arm, marks):
    ready = {}
    for path in (*ARMS, (Y, W), (OPEN, W), CLOSE, (W, OPEN)):
        for u, v in zip(path, path[1:]):
            if u != X:
                assert ready.setdefault(u, v) == v
    ready[X] = ARMS[arm][1]
    parked = set(ready) | set(INPUTS)
    holes = set(physical.chart(source)) - {X}
    # After its burst both spare payees have a resident. These six sites
    # have the same stocks after every preparation, including unused ones.
    spare = set().union(*(set(physical.chart(s)) - {X} for s in INPUTS))
    parked |= spare
    parked -= holes | {W}
    cover = parked | holes | {W}
    for _ in range(width):
        cover |= {v for u in cover for v in physical.chart(u)}
    mesh = physical.native_map(cover)
    ids = {2 * h + k: 2 * i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
    stock, mask = np.zeros_like(mesh.stock), mesh.mask.copy()
    hand = mesh.hand.copy()
    for u in parked:
        stock[ids[u]] = 1
    for u, v in ready.items():
        hand[ids[u]] = physical.chart(u).index(v)
    assert all(mask[ids[u]] == 0 for u in cover)
    if marks in ("input", "both"):
        mask[ids[source]] = 1 << INPUTS.index(source)
    if marks in ("arm", "both"):
        mask[ids[ARMS[0][2]]] = ROUTE_MARK
    bank = physical.Settlement(
        replace(mesh, stock=stock, hand=hand, mask=mask)
    ).advance()
    return bank, ids, sorted(parked), sorted(holes)


def shot(width, i, arm, marks, timing, roster, clock_journals):
    source = INPUTS[i]
    base, ids, parked, holes = apparatus(width, source, arm, marks)
    clock = [ids[OPEN], ids[CLOSE[0]]]
    science = [] if timing == "blank" else [ids[source]] * 3
    bank = physical.reserve(base, clock + science)
    batch = clock + (science if timing == "prompt" else [])
    physical.advance_reserved(bank, batch, limit=0)
    if timing == "delayed":
        while not bank.credit[ids[DELAY]]:
            assert not bank.settled
            physical.advance_reserved(bank, limit=1)
        assert bank.credit[ids[DELAY]] == 1 and not bank.credit[ids[X]]
        physical.advance_reserved(bank, science, limit=0)
    bank.advance()
    assert bank.settled and bank.stock[bank.a.sink] == 0
    sites = {i: u for u, i in ids.items()}
    books = {}
    for j in np.flatnonzero(bank.credit + bank.debit):
        u = sites[j]
        sides = physical.chart(u)
        incoming = tuple(sites[int(n)] for n in bank.priority[j] if n >= 0)
        assert set(incoming) == {v for v in sides if not physical.drain(v // 2)}, (
            u,
            incoming,
            sides,
        )
        for k, v in enumerate(sides):
            neighbour = int(bank.near[j, k])
            if physical.drain(v // 2):
                assert neighbour == bank.a.sink
            else:
                assert sites[neighbour] == v
        assert roster.setdefault(u, (sides, incoming)) == (sides, incoming)
        books[u] = bank.words(j).tobytes().hex()
    panel = {X, Y, W, OPEN, *CLOSE, *INPUTS, *holes}
    opening = {
        u: [int(base.stock[ids[u]]), int(base.hand[ids[u]]), int(base.mask[ids[u]])]
        for u in panel
    }
    # Check the public, fully expanded native journal, including any funding
    # or clock annotations omitted by the compact local-word representation.
    for u in (OPEN, *CLOSE):
        record = (u, tuple(opening[u]), books.get(u, ""))
        journal = list(bank.journal(ids[u]))
        assert clock_journals.setdefault(record, journal) == journal
    return dict(
        source=source, parked=parked, spareVacancies=holes, opening=opening, books=books
    )


def run(width):
    chart, cases, clock_journals = {}, {}, {}
    for i, arm in product(range(3), range(2)):
        for marks, timing in product(
            ("silent", "input", "arm", "both"), ("prompt", "delayed", "blank")
        ):
            case = f"{i}/{arm}/{marks}/{timing}"
            cases[case] = shot(width, i, arm, marks, timing, chart, clock_journals)
    return dict(
        X=X,
        Y=Y,
        W=W,
        opening=OPEN,
        shutter=CLOSE,
        delayTrigger=DELAY,
        inputs=INPUTS,
        arms=ARMS,
        roster=chart,
        cases=cases,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--width", default=3, type=int)
    args = parser.parse_args()
    data = json.dumps(run(args.width), separators=(",", ":"), sort_keys=True).encode()
    target = HERE / "books.json.gz"
    if args.record:
        target.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(target.read_bytes()) == data
    print("72 native input, arm, disclosure, delay and blank trials reproduced.")
