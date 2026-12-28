"""Test the physical depth labels of the complete fivefold pair survey."""

from collections import Counter
from dataclasses import replace
from functools import cache
from itertools import product
from pathlib import Path
import argparse
import gzip
import json

import numpy as np

from flights import Settlement, apparatus, opening, PROTECTED
from geometry import neighbors
from sphere202 import opposite_side

HERE = Path(__file__).resolve().parent
REFERENCE = 202


def image(home, level):
    head, tail = divmod(home, 4 ** (REFERENCE - 1))
    assert tail < 4 ** (level - 1)
    return head * 4 ** (level - 1) + tail


@cache
def protected(level):
    # At these depths each supplied IEEE dyadic placement fraction times
    # 4**level is integral, so the registered source positions scale exactly.
    with gzip.open(HERE.parents[1] / "outlets/full/books.json.gz", "rt") as stream:
        sources = json.load(stream)["geometry"]["protectedSources"]
    scaled = []
    for h in sources:
        whole, rem = divmod(h * 4**level, 4**REFERENCE)
        assert rem == 0
        scaled.append(whole)
    return {0, neighbors(level, 0)[1], *scaled}


def working(level, h):
    return h % 257 != 139 or h in protected(level)


def replay(mesh, grants, reference_names):
    stock = mesh.stock.copy()
    for i in grants:
        stock[i] += 1
    bank = Settlement(replace(mesh, stock=stock))
    frames = []
    while not bank.settled:
        past = bank.credit + bank.debit
        bank.advance(limit=1)
        frame = {}
        for i in map(int, np.flatnonzero(past != bank.credit + bank.debit)):
            label = 2 * reference_names[i // 2] + i % 2
            words = bank.words(i)[int(past[i]) :].tobytes()
            for b in words:
                if b < 3 and mesh.near[i, b] == mesh.sink:
                    target = neighbors(mesh.level, mesh.names[i // 2])[b]
                    assert not working(mesh.level, target)
            frame[str(label)] = words.hex()
        frames.append(frame)
    return frames


def configure(level, corner, width, sign):
    base, loc, ring, _ = apparatus(level, corner, width, False)
    hands = base.hand.copy()
    stocks = np.zeros_like(base.stock)
    for i, h in enumerate(ring):
        direction = neighbors(level, h).index(ring[(i + sign) % 5])
        for lane in (0, 1):
            u = loc(2 * h + lane)
            stocks[u], hands[u] = 1, direction
    return replace(base, stock=stocks, hand=hands), loc, ring


def adjacent_witness(reference, changed_author):
    corner, sign, sector = 4, -1, 1
    source, side = changed_author
    target = neighbors(REFERENCE, source)[side]
    assert target % 257 == 139 and image(target, 201) % 257 == 37
    expected = reference[str(corner)]["trials"]["-1/1"]
    sender = 2 * source
    payee = 2 * target + 1
    first = None
    for width in (1, 2):
        before, _, _ = opening(corner, sign, width)
        mesh, loc, ring = configure(201, corner, width, sign)
        assert list(mesh.names) == [image(h, 201) for h in before.names]
        frames = replay(mesh, [loc(2 * ring[sector])], before.names)
        if first is None:
            first = frames
        else:
            assert frames == first
        registered = 2 * image(target, 201) + 1
        incoming = [i for i in mesh.priority[loc(registered)] if i >= 0]
        payer = loc(2 * image(source, 201))
        receipt = 3 + incoming.index(payer)
        hits = [
            i
            for i, f in enumerate(expected)
            if side in bytes.fromhex(f.get(str(sender), ""))
        ]
        assert len(hits) == 1
        stop = hits[0]
        assert all(str(payee) not in f for f in expected)
        assert all(str(payee) not in f for f in frames[:stop])
        assert frames[stop][str(payee)] == bytes([receipt]).hex()
        for version in range(stop + 1):
            assert [
                b for b in bytes.fromhex(frames[version].get(str(sender), "")) if b < 3
            ] == [
                b
                for b in bytes.fromhex(expected[version].get(str(sender), ""))
                if b < 3
            ]
    return dict(
        corner=corner,
        case="-1/1",
        level201Sender=str(2 * image(source, 201)),
        level201Payee=str(registered),
        recipientCredit=1,
        changedAtContact=stop + 1,
        recipientIncomingWord=receipt,
        framesWithReferenceAddresses=first,
    )


def score():
    assert PROTECTED == protected(REFERENCE)
    with gzip.open(HERE / "flights.json.gz", "rt") as f:
        archive = json.load(f)
    checked, changed, recorded = set(), set(), set()
    costs = Counter()
    for corner, sign, width in product(range(12), (-1, 1), (1, 2)):
        before, _, old_ring = opening(corner, sign, width)
        mesh, loc, new_ring = configure(210, corner, width, sign)
        assert list(mesh.names) == [image(h, 210) for h in before.names]
        assert new_ring == [image(h, 210) for h in old_ring]
        for field in ("hand", "stock", "near", "active", "priority", "mask"):
            assert np.array_equal(getattr(mesh, field), getattr(before, field))
        # The canonical working status includes every protected source and receiver.
        for i, h in enumerate(before.names):
            assert (
                before.active[2 * i]
                == working(REFERENCE, h)
                == working(210, image(h, 210))
            )
            if h in checked:
                continue
            checked.add(h)
            for side in range(3):
                v, back = opposite_side(REFERENCE, h, side)
                for n in (201, 210):
                    assert opposite_side(n, image(h, n), side) == (image(v, n), back)
                    old = working(REFERENCE, v)
                    if n == 210:
                        assert working(n, image(v, n)) == old
                    elif working(n, image(v, n)) != old:
                        changed.add((h, side))
        for key, expected in archive[str(corner)]["trials"].items():
            direction, *places = map(int, key.split("/"))
            if direction != sign:
                continue
            frames = replay(mesh, [loc(2 * new_ring[j]) for j in places], before.names)
            assert frames == expected
            costs["singles" if len(places) == 1 else "pairs"] += int(width == 1)
            recorded.update((int(h) // 2) for frame in frames for h in frame)
    # Status changes touching sites that actually authored a reference payment
    # are reported separately from changes in the passive outer collar.
    active_changes = [(u, k) for u, k in sorted(changed) if u in recorded]
    assert costs == {"singles": 120, "pairs": 360}
    (changed_author,) = active_changes
    return dict(
        reference=REFERENCE,
        comparison=210,
        adjacentControl=201,
        collars=[1, 2],
        matchedReleases=dict(costs),
        commissionedHomes=len(checked),
        checkedDirectedDoors=3 * len(checked),
        authoredHomes=len(recorded),
        adjacentChangedTargetStatuses=len(changed),
        changedDoorsAtAuthors=[[str(u), k] for u, k in active_changes],
        adjacentWitness=adjacent_witness(archive, changed_author),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = score()
    payload = json.dumps(result, indent=2) + "\n"
    destination = HERE / "levels.json"
    if args.write:
        destination.write_text(payload)
    assert destination.read_text() == payload
    print(
        result["matchedReleases"],
        result["checkedDirectedDoors"],
        "directed doors",
        result["adjacentChangedTargetStatuses"],
        "changed adjacent-depth target statuses",
    )
