"""Continue the original incoming witness onto a third inlet of the outgoing observer."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE.parent / "geometry.py"))
whole = G["whole"]


def shoot(port, span, flip, slow):
    inc = G["entrance"]()
    line = G["COAST"]["rail"](port)
    guide, sites, hand = G["fixture"](2000)
    h, f = inc["start"], inc["finish"]
    os = line["slow" if slow else "signal"]
    op = line["pilots"][4]
    oh, of = os[0], os[-1]
    source = inc["returnDump"][inc["science"][-2]]
    sig, pil, lead = inc["science"], inc["pilots"][18], inc["lead"]
    last = next(v for v in whole.chart(of) if v not in (os[-2], op[-2]))
    long_hit = port == 2 and span >= 21
    dump = (1809 if slow else 1911) if long_hit else {0: 1996, 2: 1892}[port]
    busy = (
        sites
        | set(sig)
        | set(pil)
        | set(lead)
        | set(os)
        | set(op)
        | {inc["sourceDump"], line["dump"]}
    )
    if span:
        relay = next(
            (
                (*route, of)
                for v in whole.chart(source)
                for route in G["exact"](source, v, span - 1, busy, last)
            ),
            None,
        )
        assert relay is not None, (port, span, last, dump)
    else:
        relay = ()
    for route in (sig, pil, os, op):
        for u, v in zip(route[1:-1], route[2:]):
            hand[u] = whole.chart(u).index(v)
    for route in (lead, relay):
        for u, v in zip(route, route[1:]):
            hand[u] = whole.chart(u).index(v)
    hand[h] = whole.chart(h).index(pil[1])
    hand[oh] = whole.chart(oh).index(os[1])
    hand[line["trap"]] = whole.chart(line["trap"]).index(oh)
    hand[of] = whole.chart(of).index(os[-2] if long_hit else op[-2])
    empty = {p["trap"] for p in guide["ports"].values()} - {line["trap"]}
    empty.update((of, line["dump"], inc["sourceDump"]))
    if dump not in relay:
        empty.add(dump)
    if not span:
        empty.add(source)
    assert (empty - {of}).isdisjoint(
        set(sig) | set(pil) | set(lead) | set(os) | set(op) | set(relay)
    )
    area = (
        sites | set(sig) | set(pil) | set(lead) | set(os) | set(op) | set(relay) | empty
    )
    collar = {of}
    for _ in range(8):
        collar |= {v for u in collar for v in whole.chart(u) if not whole.drain(v // 2)}
    area |= collar
    mesh = whole.native_map(area)
    ids = {u: 2 * mesh.names.index(u // 2) + u % 2 for u in area}
    phys = {i: u for u, i in ids.items()}
    hands, stock, priority = mesh.hand.copy(), mesh.stock.copy(), mesh.priority.copy()
    for u, k in hand.items():
        hands[ids[u]] = k
    for u in empty:
        stock[ids[u]] = 0
    if flip:
        for u in (f, of):
            row = priority[ids[u]]
            row[:] = [*reversed([q for q in row if q >= 0]), *[q for q in row if q < 0]]
    donors = [h, h, h, oh]
    driver = guide["ports"][port]["donors"][0] if port else None
    if driver:
        donors.append(driver)
    cold = whole.Settlement(
        replace(mesh, hand=hands, stock=stock, priority=priority)
    ).advance()
    b = whole.reserve(cold, [ids[u] for u in donors])

    def until(end):
        for _ in range(110):
            if end():
                return
            assert not b.settled
            b.advance(limit=1)
        raise AssertionError("Missing receipt.")

    def give(xs):
        whole.advance_reserved(b, [ids[u] for u in xs], limit=0)

    def c(u):
        return int(b.credit[ids[u]])

    def d(u):
        return int(b.debit[ids[u]])

    give([h, h])
    until(lambda: c(inc["sourceDump"]) == 1)
    give([h])
    until(lambda: c(2027) == 1)
    assert d(2027) == 0
    if driver:
        give([driver])
    until(lambda: d(oh) == 1)
    give([oh])
    until(lambda: c(of) == (3 if span else 2))
    assert not b.stock[mesh.sink] and (driver is None or c(2002) == 1)
    pages = {
        phys[int(i)]: b.words(i).tobytes().hex()
        for i in np.flatnonzero(b.credit + b.debit)
    }
    return dict(pages=pages, relay=relay, dump=dump)


def run():
    near, priority, trials = {}, {}, {}
    for p, spans in [
        (2, (0, 17, 19, 21, 23, 25)),
        (0, (0, 5, 9, 13, 15, 17, 19, 21, 25, 29)),
    ]:
        for n in spans:
            for flip in (False, True):
                for slow in (False, True) if p == 2 else (False,):
                    row = shoot(p, n, flip, slow)
                    for u in row["pages"]:
                        near[u] = whole.chart(u)
                        priority[u] = whole.priorities(u)
                    trials[f"{p}/{n}/{int(flip)}/{int(slow)}"] = row
    return dict(near=near, priority=priority, trials=trials)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Replayed the cross-clock witness and its dark and delay controls.")
