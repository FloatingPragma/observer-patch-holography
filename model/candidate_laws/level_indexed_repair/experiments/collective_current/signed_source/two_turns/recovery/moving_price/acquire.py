"""Measure three witnessed local prices at specified paid events of a free flight."""

import argparse
import ctypes
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import recover as lab
from engine import FIELDS, View, native

turns, sphere = lab.turns, lab.turns.sphere
read_books = runpy.run_path(str(HERE.parents[1] / "read.py"))["read_books"]
SITES = (33358346, 33358363)


def version(bank, i):
    return int(bank.debit[i] + bank.credit[i])


def retained(bank, u):
    return [version(bank, u), int(bank.credit[u])]


def attempt(bank, ids, site):
    i = ids[site]
    peers = sphere.chart(site)
    opening = {u: retained(bank, ids[u]) for u in (site, *peers)}
    script = np.array([i], dtype=np.int32)
    view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
    error = native().mounted(
        ctypes.byref(view),
        bank.a.sink,
        bank.a.bea,
        bank.front.shape[1],
        script.ctypes.data,
        1,
    )
    if error == 8:
        assert all(retained(bank, ids[u]) == old for u, old in opening.items())
        return dict(refused=opening[site])
    assert error == 0 and version(bank, i) == opening[site][0] + 1
    word = int(bank.words(i)[-1])
    side = word % 8
    peer = peers[side]
    j = ids[peer]
    assert all(version(bank, ids[u]) == opening[u][0] + int(u == peer) for u in peers)
    counterword = int(bank.words(j)[-1])
    priority = bank.priority[j].tolist()
    assert counterword == word - word % 8 + 3 + priority.index(i)
    ordinal = int(bank.sent[i, side])
    assert ordinal == sum(int(w) % 8 == 3 + priority.index(i) for w in bank.words(j))
    return dict(
        ticket=[site, side, ordinal],
        payee=peer,
        issue=retained(bank, i),
        intake=retained(bank, j),
        words=[word, counterword],
    )


def assay(base, ids, site):
    bank = sphere.reserve(base, {ids[site]: 5})
    events = []
    sent = 0
    grants = 0
    while sent < 3:
        row = attempt(bank, ids, site)
        if "refused" in row:
            assert grants < 4
            sphere.advance_reserved(bank, [ids[site]], limit=0)
            grants += 1
        else:
            sent += 1
        events.append(row)
    return dict(start=retained(base, ids[site]), events=events)


def delay(base, ids, site, driver):
    bank = sphere.reserve(base, {ids[driver]: 12})
    inputs = []
    count = 0
    while count < 3:
        row = attempt(bank, ids, driver)
        inputs.append(row)
        if "refused" in row:
            sphere.advance_reserved(bank, [ids[driver]], limit=0)
        elif row["payee"] == site:
            count += 1
            output = attempt(bank, ids, site)
            assert "ticket" in output
            inputs.append(output)
    return bank, inputs


def unrestricted(base, ids, roster, site):
    bank = base
    outcomes = {}
    books = []
    for n in range(1, 5):
        bank, rows = turns.stage(bank, ids, [site], roster)
        books.append(rows)
        for w in bytes.fromhex(rows.get(str(site), "")):
            if w % 8 < 3:
                outcomes.setdefault(w % 8, n)
        if len(outcomes) == 3:
            break
    assert len(outcomes) == 3
    return books


def chain(words, roster, source):
    local, sends = read_books(words, roster)
    legs = []
    u = source
    while True:
        following = [v for kind, v, tag in local.get(u, []) if kind == "out"]
        if not following:
            break
        (v,) = following
        legs.append((u, v))
        u = v
        assert len(legs) <= 21
    assert len(legs) == 21 == sum(sends.values())
    return legs


def flight(ready, ids, roster, source, original, all_sites, driver):
    path = chain(original, roster, source)
    bank = sphere.reserve(ready, [ids[source]])
    sphere.advance_reserved(bank, [ids[source]], limit=0)
    positions = {
        u: next(k for k, (_, v) in enumerate(path, 1) if v == u) for u in all_sites
    }
    readings = {u: {} for u in all_sites}
    flight_tickets = []
    for k, (u, v) in enumerate(path, 1):
        i, j = ids[u], ids[v]
        start = version(bank, j)
        old = version(bank, i)
        while version(bank, j) == start:
            assert not bank.settled
            sphere.advance_reserved(bank, limit=1)
        assert version(bank, j) == start + 1 and version(bank, i) == old + 1
        w = int(bank.words(i)[-1])
        side = w % 8
        assert sphere.chart(u)[side] == v and int(
            bank.words(j)[-1]
        ) == 3 + bank.priority[j].tolist().index(i)
        event = dict(
            ticket=[u, side, int(bank.sent[i, side])],
            payee=v,
            issue=retained(bank, i),
            intake=retained(bank, j),
        )
        flight_tickets.append(event)
        for target, arrival in positions.items():
            label = {arrival - 1: "upstream", arrival: "arrival"}.get(k)
            if target != all_sites[-1] and k == arrival + 1:
                label = "forwarded"
            if k == len(path) and target != all_sites[-1]:
                label = "collected"
            if label:
                readings[target][label] = dict(after=event, **assay(bank, ids, target))
    sphere.advance_reserved(bank)
    assert bank.settled
    full = {
        str(u): bank.words(i)[version(ready, i) :].tobytes().hex()
        for u, i in ids.items()
        if version(bank, i) > version(ready, i)
    }
    assert full == original
    catcher = all_sites[-1]
    changed, wait = delay(bank, ids, catcher, driver)
    readings[catcher]["threeTicks"] = assay(changed, ids, catcher)
    return dict(
        source=source,
        flight=flight_tickets,
        readings=readings,
        delay=wait,
        freePrice=unrestricted(bank, ids, roster, catcher),
    )


def run(width):
    reference = json.loads(
        gzip.decompress((HERE.parents[1] / "side_contact/books.json.gz").read_bytes())
    )
    rosters = [{}, {}]
    settings = []
    for p in (0, 1):
        base, ids = lab.opening(width, p, 1, reference["reporters"])
        for b in (0, 1):
            roster = rosters[p]
            catcher = turns.WITNESSES[b]
            driver = turns.CLOSERS[b]
            setup = [
                turns.ARMS[0][1],
                turns.FORKS[1] if b else turns.TASKS[0],
                turns.PAYERS[0][0],
                turns.PAYERS[1][0],
            ]
            ready, prepared = turns.stage(base, ids, setup, roster)
            cases = []
            names = (*SITES, catcher)
            witnesses = set(names) | {driver}
            witnesses.update(v for u in (*names, driver) for v in sphere.chart(u))
            for u in witnesses:
                slots = [
                    2 * base.a.names[j // 2] + int(j % 2)
                    for j in base.a.priority[ids[u]]
                    if j >= 0
                ]
                physical = [list(sphere.chart(u)), slots]
                assert roster.setdefault(str(u), physical) == physical
            dark = {u: assay(ready, ids, u) for u in names}
            direct = {}
            for u in names:
                one = sphere.reserve(ready, [ids[u]])
                sphere.advance_reserved(one, [ids[u]], limit=0)
                direct[u] = assay(one, ids, u)
            captive, words = turns.stage(ready, ids, [catcher], roster)
            assert not words
            dark_price = unrestricted(ready, ids, roster, catcher)
            direct_price = unrestricted(captive, ids, roster, catcher)
            short, short_words = turns.stage(ready, ids, [turns.TASKS[b]], roster)
            assert (
                sum(
                    int(w) % 8 < 3
                    for raw in short_words.values()
                    for w in bytes.fromhex(raw)
                )
                == 1
            )
            short_price = unrestricted(short, ids, roster, catcher)
            for source, _ in turns.SOURCES:
                original = next(
                    r
                    for r in reference["exposures"]
                    if (
                        r["priority"],
                        r["right"],
                        r["contact"],
                        r["bystanders"],
                        r["mode"],
                        r["source"],
                    )
                    == (p, b, 1, [0, 0], "science", source)
                )
                assert prepared == original["setup"]
                _, control = turns.stage(ready, ids, [source], roster)
                assert control == original["science"][0]
                cases.append(flight(ready, ids, roster, source, control, names, driver))
                if source == turns.SOURCES[0][0]:
                    path = chain(control, roster, source)
                    suffixes = []
                    for start, _ in path:
                        stopped, acquired = turns.stage(ready, ids, [start], roster)
                        suffixes.append(
                            dict(
                                source=start,
                                flight=acquired,
                                freePrice=unrestricted(stopped, ids, roster, catcher),
                            )
                        )
            settings.append(
                dict(
                    priority=p,
                    second=b,
                    catcher=catcher,
                    driver=driver,
                    setup=prepared,
                    dark=dark,
                    direct=direct,
                    darkFree=dark_price,
                    directFree=direct_price,
                    shortFlight=short_words,
                    shortFree=short_price,
                    suffixes=suffixes,
                    flights=cases,
                )
            )
    return dict(rosters=rosters, settings=settings)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    data = run(7)
    assert data == run(10)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if args.record:
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("12 flights agree at both collars")
