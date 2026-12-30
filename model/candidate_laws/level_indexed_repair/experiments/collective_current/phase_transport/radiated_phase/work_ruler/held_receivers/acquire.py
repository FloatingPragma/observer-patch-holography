"""Expose five passive counters, then buy extra work on independent continuations."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
RIG = LAB["RIG"]
POINTS = tuple((x, -3) for x in (1, 4, 7, 10, 13))
Settlement = LAB["Settlement"]


def name(a, i):
    return int(2 * a.names[i // 2] + i % 2)


def geometry(a, coord):
    lookup = {h: i for i, h in enumerate(a.names)}
    buyers = [name(a, coord[p]) for p in POINTS]
    doors = {}
    observed = {u for p in POINTS for u in [coord[p], *a.near[coord[p]]]}
    for u in sorted(observed):
        assert a.active[u] and all(i != a.sink for i in a.near[u])
        doors[name(a, u)] = [name(a, i) for i in a.near[u]]
    return buyers, doors, {u: 2 * lookup[u // 2] + u % 2 for u in doors}


def arm(b, coord, setting, shift=0):
    mounted = []
    for side in RIG["ARMS"][setting]:
        path = [(x + shift, y) for x, y in RIG["PATHS"][side]]
        for p, q in zip(path, path[1:]):
            event = LAB["PULSE"]["BASE"]["PAY"](b, coord[p])
            assert list(map(int, event[:2])) == [
                name(b.a, coord[p]),
                name(b.a, coord[q]),
            ]
            mounted.append(event)
    b.advance()
    assert b.settled
    return mounted


def words(b, ix):
    return {u: b.words(i).tobytes().hex() for u, i in ix.items()}


def expose(radius, shift=0):
    a, coord = LAB["WIDE"]["opening"](radius, False)
    buyers, doors, ix = geometry(a, coord)
    science = {}
    for setting in RIG["ARMS"]:
        b = Settlement(a)
        paid = arm(b, coord, setting, shift)
        science[setting] = {"paid": paid, "books": words(b, ix)}
    return {"points": POINTS, "buyers": buyers, "doors": doors, "science": science}


def purchases(wide=False):
    from continuation import reserve, advance_reserved

    a, ix_on_mesh, coord, _, rim, _ = LAB["setup"](220 if wide else 150)
    if wide:
        striped, locations = LAB["WIDE"]["opening"](64, False)
        stock, hand = a.stock.copy(), a.hand.copy()
        for i in range(striped.sink):
            j = ix_on_mesh(name(striped, i))
            assert a.active[j] == striped.active[i]
            stock[j], hand[j] = striped.stock[i], striped.hand[i]
        a = replace(a, stock=stock, hand=hand)
        coord = {p: ix_on_mesh(name(striped, i)) for p, i in locations.items()}
    buyers, doors, ix = geometry(a, coord)
    b = Settlement(a)
    paid = arm(b, coord, "both")
    assert int(b.sent[rim].sum()) == 0
    original = words(b, ix)
    sales = {}
    for n in (96, 192):
        for u in buyers:
            grant = {ix[u]: n}
            f = reserve(b, grant)
            advance_reserved(f, grant)
            assert f.settled and not f.remaining and int(f.sent[rim].sum()) == 0
            assert f.funding_log == {(ix[u], len(original[u]) // 2): (n,)}
            tails = {}
            for v, book in words(f, ix).items():
                assert book.startswith(original[v])
                tails[v] = book[len(original[v]) :]
            sales[f"{u}/{n}"] = tails
    return {
        "buyers": buyers,
        "doors": doors,
        "paid": paid,
        "before": original,
        "sales": sales,
    }


def record(file, result, save):
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    if save and not file.exists():
        file.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(file.read_bytes())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    target = parser.add_mutually_exclusive_group()
    target.add_argument("--work", action="store_true")
    target.add_argument("--wide-work", action="store_true")
    target.add_argument("--wider", action="store_true")
    target.add_argument("--local", action="store_true")
    args = parser.parse_args()
    assert __debug__
    if args.wide_work:
        record(HERE / "wide_work.json.gz", purchases(wide=True), args.record)
    elif args.work:
        record(HERE / "work.json.gz", purchases(), args.record)
    elif args.wider:
        record(HERE / "wider.json.gz", expose(64), args.record)
    elif args.local:
        record(HERE / "local.json.gz", expose(44, shift=12), args.record)
    else:
        record(HERE / "science.json.gz", expose(44), args.record)
