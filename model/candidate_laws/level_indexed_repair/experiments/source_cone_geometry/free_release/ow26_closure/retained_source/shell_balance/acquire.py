"""Weigh a prepared source on five closed cuts with ordinary paid transfers."""

import argparse
import gzip
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE.parent / "acquire.py"))["RIG"]
CENTER = 2


def layers():
    groups = [[CENTER]]
    visited = {CENTER}
    for _ in range(6):
        new = {v for u in groups[-1] for v in RIG["chart"](u)} - visited
        groups.append(sorted(new))
        visited.update(new)
    return groups


def prepare(width):
    from continuation import advance_reserved, reserve
    from engine import Settlement

    mesh, loc, _ = RIG["opening"](0, 1, width)
    groups = layers()
    readers = [u for layer in groups for u in layer]
    outer = groups[-1]
    inside = set(readers) - set(outer)
    homes = sorted(RIG["chart"](CENTER))
    previous = json.loads(
        gzip.decompress((HERE.parent / "books.json.gz").read_bytes())
    )["collars"]["2"]
    assert set(previous["targets"][0]) == set(homes)
    assert all(mesh.active[loc(h)] for h in readers)
    roster = {str(h): RIG["roster"](mesh, h) for h in readers}

    def fund(bank, houses):
        indices = [loc(h) for h in houses]
        child = reserve(bank, indices)
        advance_reserved(child, indices)
        assert child.settled
        return child

    def words(start, end):
        result = {}
        for h in readers:
            k = loc(h)
            since = int(start.credit[k] + start.debit[k])
            if end.credit[k] + end.debit[k] > since:
                result[str(h)] = end.words(k)[since:].tobytes().hex()
        return result

    def price(bank, house):
        h = loc(house)
        cp = reserve(bank, [h, h])
        for cost in (1, 2):
            advance_reserved(cp, [h], limit=0)
            while not cp.settled and cp.debit[h] == bank.debit[h]:
                cp.advance(limit=1)
            if cp.debit[h] > bank.debit[h]:
                both = words(bank, cp)
                assert len(both) == 2 and all(len(raw) == 2 for raw in both.values())
                return [cost, both]
        raise AssertionError("No witnessed payment")

    initial = fund(Settlement(mesh).advance(), previous["hubs"])
    infill = sorted(h for h in inside.difference(homes) if initial.stock[loc(h)] == 0)
    full = fund(initial, infill)
    assert np.array_equal(full.credit, initial.credit)
    assert np.array_equal(full.debit, initial.debit)
    assert all(full.stock[loc(h)] == int(h not in homes) for h in inside)

    sources = {
        "".join(map(str, ix)) or "blank": [homes[i] for i in ix]
        for n in range(4)
        for ix in combinations(range(3), n)
    }
    sources["paid"] = [CENTER] * 3

    def source_bank(source):
        funded = fund(initial, source)
        start = fund(funded, infill)
        assert np.array_equal(funded.debit, start.debit) and np.array_equal(
            funded.credit, start.credit
        )
        return start, words(initial, funded)

    return dict(
        mesh=mesh,
        loc=loc,
        groups=groups,
        roster=roster,
        infill=infill,
        fund=fund,
        words=words,
        price=price,
        sources=sources,
        source_bank=source_bank,
        previous=previous,
        homes=homes,
    )


def acquire(width, rounds=None):
    rig = prepare(width)
    from continuation import advance_reserved, reserve

    mesh, loc = rig["mesh"], rig["loc"]
    groups, homes = rig["groups"], rig["homes"]
    fund, words, price = rig["fund"], rig["words"], rig["price"]
    outer = groups[-1]
    cases = {}
    clipped = 0
    for name, source in rig["sources"].items():
        start, prep = rig["source_bank"](source)
        if name == "paid":
            assert prep == rig["previous"]["rows"]["paid/0"]["source"]
        idle = fund(start, [])
        assert np.array_equal(idle.credit, start.credit) and np.array_equal(
            idle.debit, start.debit
        )
        first = fund(start, [CENTER] * 3)
        again = fund(first, [CENTER] * 3)
        trials = {}
        end = start
        maximum = rounds or 33
        for sweep in range(1, maximum + 1):
            before = end
            tickets = [loc(h) for h in outer]
            end = reserve(before, tickets)
            for ticket in tickets:
                advance_reserved(end, [ticket])
                assert end.settled
            trials[str(sweep)] = words(before, end)
            if rounds is None and name == "blank" and sweep in (1, 2, 4, 8, 16, 32):
                if all(price(end, h)[0] == 1 for h in homes):
                    rounds = sweep + 1
            if rounds is not None and sweep >= rounds:
                break
        if rounds is None:
            rounds = maximum
        for bank in (again, end):
            for k in np.flatnonzero(bank.debit > start.debit):
                h = 2 * mesh.names[k // 2] + int(k % 2)
                for i, other in enumerate(RIG["chart"](h)):
                    if (
                        bank.sent[k, i] > start.sent[k, i]
                        and other // 2 not in mesh.names
                    ):
                        clipped += 1
        cases[name] = dict(
            preparation=prep,
            first=words(start, first),
            second=words(first, again),
            exterior=trials,
            prices={
                label: [price(bank, h) for h in homes]
                for label, bank in (("start", start), ("first", first), ("end", end))
            },
            collected=[
                int(bank.stock[mesh.sink] - start.stock[mesh.sink])
                for bank in (again, end)
            ],
        )
    assert clipped == 0, (width, clipped)
    return dict(
        layers=groups,
        homes=homes,
        rosters=rig["roster"],
        infill=rig["infill"],
        rounds=rounds,
        cases=cases,
    )


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("--record", action="store_true")
    record = cli.parse_args().record
    small = acquire(10)
    assert small == acquire(14, small["rounds"])
    raw = json.dumps(small, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if record:
        archive.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print(
        "Both collars agree through",
        small["rounds"],
        "exterior sweeps on all nine preparations.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
