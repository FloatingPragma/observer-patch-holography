"""Measure reversible prices by adding a survey to the original native stripe cut."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SPATIAL = run_path(str(HERE.parent / "spatial/acquire.py"))
ACQ, RIG = SPATIAL["ACQ"], SPATIAL["RIG"]
from continuation import reserve, advance_reserved


def exposure(level, rev, setting, original):
    disc, xy, _, orbits, motors, contact_routes = SPATIAL["layout"](level, 0)
    coords = RIG["TABLE"]
    b, ids, _ = SPATIAL["PROBE"]["prepare"](
        ACQ["TEMPLATE"],
        (level, 0, False, 0),
        rev,
        changes=(),
        hands=tuple(tuple(h for h, _ in lane) for lane in coords),
        counts=tuple(n for _, n in coords[0]),
    )
    early = []
    for route, phase in zip(orbits, setting, strict=True):
        if phase is not None:
            for s in (-2, -1):
                early.append(ACQ["PAY"](b, ids[xy[route[(phase + s) % 8]]]))
    assert early == original["early"]
    published = list(set(motors).union(*contact_routes))
    indices = [ids[xy[r[0]]] for r in orbits]
    motor = ids[xy[motors[1]]]
    roster = set(indices) | {motor}
    roster |= {int(i) for u in tuple(roster) for i in b.near[u]}

    def name(i):
        return int(b.a.names[i // 2]) * 2 + i % 2 if 0 <= i < b.a.sink else None

    chart = {
        str(name(u)): [[name(int(i)) for i in a[u]] for a in (b.near, b.priority)]
        for u in roster
    }
    cut = {u: len(b.words(ids[xy[u]])) for u in published}
    old = len(b.words(indices[1]))
    clock = 3 + b.priority[indices[1]].tolist().index(motor)
    max_ticks = 2 if level == 5 else 3
    ticks, snapshots = 0, {}
    old_names = set(b.a.names)
    # A physical neighbour absent from a bounded chart is distinguished from
    # an actual collector. This diagnostic has no role in the prices.
    rim = []
    if level == 202:
        for i in range(b.a.sink):
            if b.a.active[i] and b.a.names[i // 2] not in (0, 3):
                for door in np.flatnonzero(b.near[i] == b.a.sink):
                    if (
                        RIG["LAB"]["discs"]["near"](b.a.names[i // 2])[door]
                        not in old_names
                    ):
                        rim.append((i, door))
    while ticks < max_ticks:
        assert not b.settled
        b.advance(limit=1, reverse=rev)
        w = b.words(indices[1])
        inc = sum(x % 8 == clock for x in map(int, w[old:]))
        old = len(w)
        if not inc:
            continue
        assert inc == 1
        ticks += 1
        if ticks not in (1, max_ticks):
            continue
        prefix = b.credit + b.debit
        pages = {str(name(u)): b.words(u).tobytes().hex() for u in roster}
        columns = {}
        offers = [(None, 0)] + [(u, n) for n in (96, 192) for u in indices]
        if ticks == max_ticks and setting == (None, None, None):
            offers.append((motor, 96))
        for buyer, dose in offers:
            funds = {} if buyer is None else {buyer: dose}
            trial = reserve(b, funds)
            advance_reserved(trial, funds, reverse=rev)
            assert trial.settled and not trial.remaining
            if dose:
                assert trial.funding_log[(buyer, int(prefix[buyer]))][-1] == dose
            books = {
                str(name(u)): trial.words(u)[prefix[u] :].tobytes().hex()
                for u in roster
            }
            boundary = sum(int(trial.sent[i, k] - b.sent[i, k]) for i, k in rim)
            columns[f"{name(buyer) if buyer is not None else 'none'}/{dose}"] = dict(
                books=books, rim=boundary
            )
        snapshots[str(ticks)] = dict(pages=pages, columns=columns)
    b.advance(reverse=rev)
    assert b.settled and all(
        b.words(ids[xy[u]])[cut[u] :].tobytes().hex()
        == original["books"][str(disc.sparse(u))]
        for u in published
    )
    return dict(
        centres=list(map(name, indices)),
        motor=name(motor),
        chart=chart,
        early=early,
        cuts=snapshots,
    )


def main():
    prior = json.loads(
        gzip.decompress((HERE.parent / "spatial/books.json.gz").read_bytes())
    )
    complementary = "--complement" in sys.argv
    menus = (
        ((4, 0, 4),) if complementary else ((None, None, None), (0, 0, 0), (0, 4, 0))
    )
    files = {}
    for level, rev in ((202, False), (202, True), (5, False)):
        rows = {}
        for setting in menus:
            label = "/".join("off" if k is None else str(k) for k in setting)
            rows[label] = exposure(
                level, rev, setting, prior[f"{level}/0/0/{int(rev)}"][label]
            )
            print(level, int(rev), label, flush=True)
        if complementary:
            files[f"{level}/{int(rev)}"] = rows["4/0/4"]
        else:
            save(HERE / f"books{level}-{int(rev)}.json.gz", rows)
    if complementary:
        save(HERE / "complement.json.gz", files)


def save(f, data):
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    if "--record" in sys.argv[1:] and not f.exists():
        f.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(f.read_bytes()) == raw


if __name__ == "__main__":
    assert __debug__ and all(x in ("--record", "--complement") for x in sys.argv[1:])
    main()
