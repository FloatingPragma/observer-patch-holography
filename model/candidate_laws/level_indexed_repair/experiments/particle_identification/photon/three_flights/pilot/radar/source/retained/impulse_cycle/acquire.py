"""Condition one guide by counted native payments before a separate free release."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
physics, design = LAB["physics"], LAB["design"]
reserve, advance, assay = LAB["reserve"], LAB["advance"], LAB["assay"]
pages = LAB["P"]["pages"]


def increments(before, after):
    assert all(after[h].startswith(s) for h, s in before.items())
    return {
        h: s[len(before.get(h, "")) :]
        for h, s in after.items()
        if s != before.get(h, "")
    }


def prepare(mesh, loc, science, source):
    ref, _, closing = design["find"]()
    stock = np.zeros_like(mesh.stock)
    hand = np.zeros_like(mesh.hand)
    for path in (ref, science, closing[::-1]):
        for u, v in zip(path[1:-1], path[2:]):
            assert not stock[loc[u]]
            stock[loc[u]] = 1
            hand[loc[u]] = physics["chart"](u).index(v)
    stop = 189 if source == "diverted" else 1603
    if source == "diverted":
        stock[loc[189]] = 0
    for u, v in ((1940, 2035), (160, 167), (167, 164), (164, stop)):
        stock[loc[u]] = 1
        hand[loc[u]] = physics["chart"](u).index(v)
    order = np.sort(np.where(mesh.near == mesh.sink, -1, mesh.near), axis=1)
    order[loc[160]] = [loc[u] for u in (417, 1601, 167)]
    bank = physics["Settlement"](
        replace(
            mesh, stock=stock, hand=hand, priority=order, mask=np.zeros_like(mesh.mask)
        )
    ).advance()
    grant = {} if source == "vacant" else {loc[1603 if source == "direct" else 1940]: 1}
    bank = reserve(bank, grant)
    advance(bank, grant)
    return bank


def discharge(bank, loc, site):
    i = loc[site]
    # One spare reservation keeps independent replays possible after collection.
    child = reserve(bank, {i: 2})
    advance(child, {i: 1}, limit=0)
    while child.credit.sum() == bank.credit.sum():
        assert not child.settled
        advance(child, limit=1)
    (buyer,) = np.flatnonzero(child.credit != bank.credit)
    assert child.credit[buyer] == bank.credit[buyer] + 1
    assert child.debit.sum() == bank.debit.sum() + 1
    child.stock[buyer] -= 1
    child.stock[child.a.sink] += 1
    advance(child)
    assert np.array_equal(child.stock[:-1], bank.stock[:-1])
    assert child.debit.sum() == bank.debit.sum() + 1
    return child


def openings(width):
    ref, _, closing = design["find"]()
    nodes = set(ref + closing) | {164, 1603}
    for route in design["base"].values():
        nodes.update(route)
    for _ in range(width):
        nodes |= {v for u in nodes for v in physics["chart"](u)}
    mesh = physics["native_map"](nodes)
    loc = {2 * h + k: 2 * i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
    for sector in (4, 2):
        for source in ("vacant", "direct", "routed", "diverted"):
            original = prepare(mesh, loc, design["base"][sector, 1], source)
            opened = pages(original, loc)
            for site in (1940, 160):
                bank = original
                for count in range(4):
                    if count:
                        bank = discharge(bank, loc, site)
                    yield (f"{sector}/{source}/{site}/{count}", bank, loc, site, opened)


def acquire(width):
    result = {}
    archived = json.loads(
        gzip.decompress((HERE.parent / "flight.json.gz").read_bytes())
    )
    for key, bank, loc, site, opened in openings(width):
        prefix = pages(bank, loc)
        flight = reserve(bank, {loc[1947]: 2})
        advance(flight)
        assert pages(flight, loc) == prefix
        advance(flight, {loc[1947]: 1})
        sector, source, _, count = key.split("/")
        reference = archived[f"{sector}/1/{source}/2/0"]
        assert opened == reference["formation"]
        if count == "0":
            assert pages(flight, loc) == reference["1"]
        result[key] = dict(
            formation=opened,
            command=increments(opened, prefix),
            source=assay(bank, loc),
            door=assay(bank, loc, site),
            flight=increments(prefix, pages(flight, loc)),
        )
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use enabled assertions. --record creates a new archive.")
    rows = acquire(2)
    assert rows == acquire(3)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "receipts.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(rows), "native experiments on each collar")
