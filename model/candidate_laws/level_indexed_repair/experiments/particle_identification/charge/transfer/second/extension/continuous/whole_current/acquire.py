"""Acquire local journals of 24 ordinary flights and the next issue at their stops."""

from dataclasses import replace
import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
NATIVE = run_path(str(HERE.parent / "acquire.py"))
PHYSICAL = NATIVE["physical"]


def apparatus(routes, width):
    cover = {u for route in routes for u in route}
    for _ in range(width):
        cover |= {v for u in cover for v in PHYSICAL.chart(u)}
    mesh = PHYSICAL.native_map(cover)
    ids = {
        2 * home + lane: 2 * j + lane
        for j, home in enumerate(mesh.names)
        for lane in (0, 1)
    }
    return mesh, ids


def flight(mesh, ids, names, order, route, roster):
    stock = np.zeros_like(mesh.stock)
    hand = np.zeros_like(mesh.hand)
    initial = {}
    for u, v in zip(route, route[1:]):
        initial.setdefault(u, v)
    for u in set(route):
        stock[ids[u]] = 1
        if u in initial:
            hand[ids[u]] = PHYSICAL.chart(u).index(initial[u])
        incoming = tuple(names[int(j)] for j in order[ids[u]] if j >= 0)
        directions = tuple(PHYSICAL.chart(u))
        assert roster.setdefault(u, (directions, incoming)) == (directions, incoming)
    bank = PHYSICAL.Settlement(
        replace(
            mesh, stock=stock, hand=hand, priority=order, mask=np.zeros_like(mesh.mask)
        )
    ).advance()
    assert bank.settled and not bank.credit.any() and not bank.debit.any()
    grant = [ids[route[0]]]
    bank = PHYSICAL.reserve(bank, grant)
    PHYSICAL.advance_reserved(bank, grant, limit=0)
    target = ids[route[-1]]
    stop_credit = route[1:].count(route[-1])
    while bank.credit[target] < stop_credit:
        assert not bank.settled
        bank.advance(limit=1)
    assert sum(bank.debit) == sum(bank.credit) == len(route) - 1
    books = {u: bank.words(ids[u]).tobytes().hex() for u in sorted(set(route))}
    assert sum(len(w) for w in books.values()) == 4 * (len(route) - 1)
    before = int(bank.debit[target])
    while bank.debit[target] == before:
        assert not bank.settled
        bank.advance(limit=1)
    # The stop's next positive payment spends its surplus without further input.
    assert bank.debit[target] == before + 1
    return {
        "stopCredit": stop_credit,
        "books": books,
        "nextIssue": int(bank.words(target)[-1]),
    }


def collect(routes, width):
    mesh, ids = apparatus(routes, width)
    names = {j: u for u, j in ids.items()}
    output = []
    for reverse in (False, True):
        order = np.where(mesh.near == mesh.sink, -1, mesh.near)
        order = np.sort(order, axis=1)
        if reverse:
            order = order[:, ::-1].copy()
        else:
            # Move absent contacts to the end of the incoming priority list.
            order = np.sort(np.where(order < 0, mesh.sink, order), axis=1)
            order[order == mesh.sink] = -1
        roster = {}
        cases = [flight(mesh, ids, names, order, route, roster) for route in routes]
        output.append({"reverse": reverse, "roster": roster, "cases": cases})
    return output


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    options = parser.parse_args()
    routes = json.loads((HERE / "routes.json").read_text())
    data = collect(routes, 4)
    assert data == collect(routes, 7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if options.record:
        with archive.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print(
        "24 flights reproduced with both incoming priorities on both Level 202 collars."
    )
