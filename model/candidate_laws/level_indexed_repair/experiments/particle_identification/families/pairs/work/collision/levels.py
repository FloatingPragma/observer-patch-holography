"""Replay the crossed collision and its controls on complete smaller spheres."""

from dataclasses import replace
from functools import cache
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
BIG = run_path(str(HERE / "acquire.py"))
READ = run_path(str(HERE / "read.py"))
from engine import Settlement, prepare  # noqa: E402
from continuation import advance_reserved, reserve  # noqa: E402
from geometry import neighbors  # noqa: E402
from inventory import LAYOUT  # noqa: E402

WELLS = BIG["WELLS"]
PARENT = BIG["PARENT"]
UNIT = 4**201


def image(home, level):
    face, suffix = divmod(home, UNIT)
    return face * 4 ** (level - 1) + suffix


def register(u, level):
    return 2 * image(u // 2, level) + u % 2


def sites(reference):
    base, _, ring = BIG["prepared"](13, 0)
    occupied = {
        2 * base.names[i // 2] + i % 2 for i in map(int, np.flatnonzero(base.stock))
    }
    flight = {
        int(u)
        for row in PARENT["trials"].values()
        for frame in row["flight"]
        for u in frame
    }
    return (
        occupied
        | flight
        | set(reference["probe"])
        | {reference["payee"]}
        | {u for path in reference["firstPaths"] for u in path}
        | {2 * h for h in ring}
    )


def compare_geometry(homes):
    triples = {h: neighbors(202, h) for h in homes}
    collar = homes | {v for row in triples.values() for v in row}
    assert len(homes) == 36 and len(collar) == 56
    assert max(h % UNIT for h in collar) == 56
    # Only eight residues of the depth multiplier occur modulo 257.
    assert pow(4, 8, 257) == 1
    for level in range(4, 12):
        assert all(image(h, level) % 257 != 139 for h in collar)
    for level in range(1, 211):
        images = {image(h, level) for h in collar}
        good = sum(
            tuple(image(v, level) for v in row) == neighbors(level, image(h, level))
            for h, row in triples.items()
        )
        assert min(images) >= 0 and max(images) < 20 * 4**level
        if level < 3:
            assert (len(images), good) == {1: (32, 16), 2: (55, 33)}[level]
        else:
            assert len(images) == len(collar) and good == len(triples)
        if level >= 4:
            assert all(h % UNIT < 4 ** (level - 1) for h in collar)
    return collar


@cache
def complete_fixture(priority, probe):
    large, loc, ring = BIG["prepared"](13, priority)
    hand, stock = large.hand.copy(), large.stock.copy()
    for u, v in zip(probe[1:], probe):
        assert not stock[loc(u)]
        stock[loc(u)] = 1
        hand[loc(u)] = BIG["chart"](u).index(v)
    return replace(large, hand=hand, stock=stock), loc, ring


def mount(mesh, large_registers, level, priority, probe):
    large, loc, ring = complete_fixture(priority, tuple(probe))
    stock = np.zeros_like(mesh.stock)
    hand = mesh.hand.copy()
    incoming = mesh.priority.copy()
    for u in large_registers:
        v = register(u, level)
        assert mesh.active[v] and large.active[loc(u)]
        assert tuple(mesh.near[v]) == tuple(register(w, level) for w in BIG["chart"](u))
        stock[v] = large.stock[loc(u)]
        hand[v] = large.hand[loc(u)]
        big_order = [
            2 * large.names[i // 2] + int(i) % 2
            for i in large.priority[loc(u)]
            if i >= 0
        ]
        order = [register(w, level) for w in big_order]
        if u == LAYOUT[4]:
            # Recreate only the one intentionally switched receiver priority.
            assert sorted(order) == sorted(mesh.priority[v])
            incoming[v] = order
        else:
            assert order == mesh.priority[v].tolist()
    assert np.count_nonzero(stock) == np.count_nonzero(large.stock)
    return replace(
        mesh, stock=stock, hand=hand, priority=incoming, mask=np.zeros_like(mesh.mask)
    ), ring


def fresh(bank, previous, reverse):
    count = bank.credit + bank.debit
    assert not bank.stock[bank.a.sink]
    return {
        str(reverse[int(i)]): bank.words(int(i))[int(previous[i]) :].tobytes().hex()
        for i in np.flatnonzero(count != previous)
    }


def flight(mesh, starts, reverse):
    stock = mesh.stock.copy()
    for u in starts:
        stock[u] += 1
    bank = Settlement(replace(mesh, stock=stock))
    frames = []
    while not bank.settled:
        before = bank.credit + bank.debit
        bank.advance(limit=1)
        frames.append(fresh(bank, before, reverse))
    return bank, frames


def issue(bank, grants, reverse):
    before = bank.credit + bank.debit
    child = reserve(bank, grants)
    advance_reserved(child, grants)
    assert child.settled
    return child, fresh(child, before, reverse)


@cache
def original_flight(priority, probe, marks, starts):
    # The prior archive stores an unmarked flight and tagged collision.
    # Reacquire the actual tagged flight for a byte-for-byte comparison.
    large, loc, _ = complete_fixture(priority, probe)
    mask = large.mask.copy()
    for u, bits in marks:
        mask[loc(u)] = bits
    _, frames = BIG["fly"](replace(large, mask=mask), loc, starts, {})
    return frames


def replay(level, reference, enrolled, collar):
    # Use this level's actual complete opening, including the default
    # five protected source homes and its collector set.
    native = prepare(level, placement=1, stock=1)
    assert len(native.names) == 20 * 4**level
    assert all(native.active[2 * image(h, level)] for h in collar)
    reverse = {register(u, level): u for u in enrolled}
    assert len(reverse) == len(enrolled)
    paid = 0
    tested = 0
    tables = {}
    for priority, roster in enumerate(reference["rosters"]):
        original, ring = mount(native, enrolled, level, priority, reference["probe"])
        for key, expected in reference["rows"].items():
            pr, setting, mode, choice = key.split("/")
            if int(pr) != priority:
                continue
            j = int(choice)
            donors = reference["probe"][1:]
            donor = donors[j] if j < len(donors) else None
            marks = (
                {} if setting == "erased" else {u: 1 << i for i, u in enumerate(WELLS)}
            )
            if donor is not None and setting != "erased":
                marks[donor] = 1 << ((j + int(setting == "cycled")) % 3)
            mask = original.mask.copy()
            for u, bits in marks.items():
                mask[register(u, level)] = bits
            origin = mode if mode in ("0", "2", "4") else "pilots"
            starts = BIG["launch"](ring, short=0, pilots=1, mode=origin)
            if mode.startswith("standard"):
                starts.append(WELLS[int(mode[-1]) // 2])
            bank, frames = flight(
                replace(original, mask=mask),
                [register(u, level) for u in starts],
                reverse,
            )
            expected_flight = PARENT["trials"][f"{priority}/0/1/{origin}"]["flight"]
            tagged202 = original_flight(
                priority,
                tuple(reference["probe"]),
                tuple(sorted(marks.items())),
                tuple(starts),
            )
            assert BIG["unmarked"](tagged202) == expected_flight
            assert frames == tagged202
            parked, deposit = issue(bank, [register(u, level) for u in WELLS], reverse)
            probe = [] if donor is None else [register(donor, level)]
            final, collision = issue(parked, probe, reverse)
            receiver, payee = reference["probe"][0], reference["payee"]
            receiver_book = final.words(register(receiver, level)).tobytes().hex()
            witness = final.words(register(payee, level)).tobytes()
            assert expected == dict(
                deposit=deposit,
                collision=collision,
                receiver=receiver_book,
                payee=witness.hex(),
            )
            paid += sum(
                READ["ledger"](frame, roster).total()
                for frame in [*frames, deposit, collision]
            )
            tested += 1
            if mode in ("0", "2", "4") and donor is not None:
                assert len(witness) == 1 and witness[0] % 8 >= 3
                tables[priority, setting, int(mode) // 2, j] = (
                    len(witness),
                    (witness[0] >> 3).bit_count() == 1,
                )
    assert tested == 168 and len(tables) == 54
    for (pr, setting, i, j), (yield_count, match) in tables.items():
        assert yield_count == 1 and match == (
            setting != "erased" and i == (j + int(setting == "cycled")) % 3
        )
    return tested, paid


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cases = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    enrolled = sites(cases)
    collar = compare_geometry({u // 2 for u in enrolled})
    for level in (3, 4):
        count, paid = replay(level, cases, enrolled, collar)
        print(
            f"Complete Level {level}: {count} collision and control histories; {paid} bilateral payments."
        )
    print(
        "All 36 ordered home triples and all 56 distinct collar homes matched at Levels 3 through 210."
    )
