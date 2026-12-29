"""One target, two independent local start/finish comparisons and one admitted driver."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "geometry.py"))
whole, fixture, coast = G["whole"], G["fixture"], G["COAST"]


def shoot(incoming, outgoing, port, when, n, outer, length, flip, cut=False, *, return_bank=False):
    g, used, hand = fixture(2000)
    ports = g["ports"]
    h, f = incoming["start"], incoming["finish"]
    sci, pil, lead = incoming["science"], incoming["pilots"][n], incoming["lead"]
    oh, of = outgoing["gate"], outgoing["finish"]
    os, op = outgoing["signal"], outgoing["pilots"][length]
    tr, dead = outgoing["trap"], outgoing["dump"]
    first_science = n >= 16
    req = {}

    def point(u, v):
        k = whole.chart(u).index(v)
        assert u not in req or req[u] == k, (u, v, req[u])
        req[u] = k

    def interior(route):
        for u, v in zip(route[1:-1], route[2:]):
            point(u, v)

    for route in (sci, pil, os, op):
        interior(route)
    assert set(sci) & set(pil) == {h, f} and set(os) & set(op) == {oh, of}
    for u, v in zip(lead[1:-1], lead[2:]):
        point(u, v)
    point(h, pil[1] if when == "early" else sci[1])
    point(f, lead[1] if first_science else pil[-2])
    point(oh, op[1] if outer == "early" else os[1])
    point(tr, dead if outer == "early" else oh)
    # With an earlier arriving reference the next issue at F bounces it
    # back to the spent reference inlet. Otherwise it reaches the spent science inlet.
    bounced = sci[-2] if first_science else pil[-2]
    return_dump = incoming["returnDump"][bounced]
    empty = {p["trap"] for p in ports.values()} - {tr}
    empty.update((of, dead, incoming["sourceDump"], return_dump))
    assert empty.isdisjoint(
        set(os[:-1]) | set(op[:-1]) | set(sci) | set(pil) | set(lead)
    )
    area = used | set(sci) | set(pil) | set(lead) | set(os) | set(op) | empty
    mesh = whole.native_map(area)
    ids = {u: 2 * mesh.names.index(u // 2) + u % 2 for u in area}
    physical = {i: u for u, i in ids.items()}
    hands, stock, priority = mesh.hand.copy(), mesh.stock.copy(), mesh.priority.copy()
    for u, k in (hand | req).items():
        hands[ids[u]] = k
    for u in empty:
        stock[ids[u]] = 0
    if flip:
        for u in (f, of):
            row = priority[ids[u]]
            row[:] = [*reversed([x for x in row if x >= 0]), *[x for x in row if x < 0]]
    root = whole.Settlement(
        replace(mesh, stock=stock, hand=hands, priority=priority)
    ).advance()
    driver = ports[port]["donors"][0] if port else None
    grants = [h] * (3 if when == "early" else 2)
    if not cut:
        grants += [oh] * (2 if outer == "early" else 1)
        if driver:
            grants.append(driver)
    bank = whole.reserve(root, [ids[s] for s in grants])
    stamped = []
    triggers = []

    def fund(reason, sites, witness=None):
        if witness is not None:
            triggers.append(
                [
                    reason,
                    witness,
                    int(bank.credit[ids[witness]]),
                    int(bank.debit[ids[witness]]),
                ]
            )
        stamped.append(
            [
                reason,
                [
                    [
                        u,
                        int(bank.credit[ids[u]]),
                        int(bank.debit[ids[u]]),
                        sites.count(u),
                    ]
                    for u in sorted(set(sites))
                ],
            ]
        )
        whole.advance_reserved(bank, [ids[u] for u in sites], limit=0)

    def issue(u, v):
        return int(bank.sent[ids[u], whole.chart(u).index(v)])

    def credit(u):
        return int(bank.credit[ids[u]])

    def until(end):
        for _ in range(100):
            if end():
                return
            assert not bank.settled
            bank.advance(limit=1)
        raise AssertionError("Missing named contact")

    if when == "early":
        fund("incoming reference and clearing", [h, h])
        until(lambda: credit(incoming["sourceDump"]) == 1)
        fund("target", [h], incoming["sourceDump"])
    else:
        fund("target", [h])
        until(lambda: issue(h, sci[1]) == 1)
        fund("incoming reference", [h], h)
    if cut:
        until(lambda: credit(f) == 2)
    else:
        until(lambda: credit(2027) == 1)
        assert not issue(2027, 2004)
        admitted = ([driver] if driver else []) + ([oh, oh] if outer == "early" else [])
        if admitted:
            fund("2027 first receipt", admitted, 2027)
        if outer == "late":
            until(lambda: issue(oh, os[1]) == 1)
            fund("outgoing target issue", [oh], oh)
        until(lambda: credit(of) == 2)
        assert credit(f) == 2 and credit(return_dump) == 1
        if driver:
            assert credit(2002) == 1
    assert not bank.stock[mesh.sink]
    pages = {
        physical[int(i)]: bank.words(i).tobytes().hex()
        for i in np.flatnonzero(bank.debit + bank.credit)
    }
    if return_bank:
        return bank, ids
    return dict(pages=pages, grants=stamped, triggers=triggers, empty=sorted(empty))


def capture():
    incoming = G["entrance"]()
    lines = {p: coast["rail"](p) for p in (0, 2, 4)}
    trials, near, priority = {}, {}, {}

    def record(p, when, n, outer, length, flip, cut=False):
        name = f"{p}/{when}/{n}/{outer}/{length}/{int(flip)}/{int(cut)}"
        result = shoot(incoming, lines[p], p, when, n, outer, length, flip, cut)
        for u in result["pages"]:
            near[u] = whole.chart(u)
            priority[u] = whole.priorities(u)
        trials[name] = result

    for flip in (False, True):
        for when, n in (("late", 12), ("early", 16)):
            record(2, when, n, "late", 4, flip, True)
        for when, n in (("late", 8), ("early", 18), ("early", 8), ("late", 18)):
            for p in (0, 2, 4):
                for outer, length in (
                    ("late", 4),
                    ("late", 6),
                    ("late", 12),
                    ("early", 18),
                    ("early", 24),
                ):
                    if p == 0 and length in (12, 18):
                        continue
                    record(p, when, n, outer, length, flip)
    return dict(
        incoming=incoming, lines=lines, trials=trials, near=near, priority=priority
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Continuous target flights and the two coincidence controls replayed.")
