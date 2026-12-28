"""Collect three consecutive distal signals with or without separate clock pulses."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire_beams import (  # noqa: E402
    INSIDE,
    PERIOD,
    Settlement,
    advance_reserved,
    archive,
    checkpoint,
    grants,
    pay,
    prepare,
    reserve,
    settle,
    since,
)


def acquire(source, emitter, detector, pilot):
    turns = 3
    interior = set(INSIDE)
    funding = {emitter: 3 * PERIOD * turns}
    if pilot is not None:
        funding[pilot] = 3 * (turns - 1)
    bank = reserve(source, funding)
    first = checkpoint(bank)
    advance_reserved(bank, funding, limit=0)
    active = interior | set(funding)
    contacts = {h: tuple(map(int, bank.near[h])) for h in active}
    hands = {h: int(bank.hand[h]) for h in active}
    assert sum(v in interior for v in contacts[emitter]) == 1
    if pilot is not None:
        assert detector in contacts[pilot]
        assert not set(contacts[pilot]) & (interior | {emitter})
    actions = array("i")

    def issue(h):
        actions.append(h)
        v = contacts[h][hands[h]]
        hands[h] = (hands[h] + 1) % 3
        return v

    for orbit in range(turns):
        for _ in range(3 * PERIOD):
            h = issue(emitter)
            while h in interior:
                h = issue(h)
        if pilot is not None and orbit + 1 < turns:
            for _ in range(3):
                issue(pilot)
    pay(bank, actions)
    assert all(bank.hand[h] == hands[h] == source.hand[h] for h in active)
    assert all(bank.stock[h] == source.stock[h] == 1 for h in interior)
    assert int(bank.stock.sum() - source.stock.sum()) == sum(funding.values())
    return since(bank, first)


def run():
    fixed = archive(1502)
    opened = Settlement(
        prepare(202, seed=1502, stock=4, reverse_priority=True)
    ).advance()
    out = {}
    for m in (0, 8):
        source = settle(
            opened, grants(m, [(0, 3), (2, 9), (4, 13), (6, 1)], "location")
        )
        assert (
            since(source, checkpoint(opened))
            == fixed["modes"]["location"]["runs"][str(m)]["words"]
        )
        for emitter, detector in ((47, 9), (9, 47)):
            possible = [
                int(k)
                for k in source.near[detector]
                if int(k) not in INSIDE
                and int(k) in map(int, fixed["sites"])
                and not set(map(int, source.near[int(k)])) & (set(INSIDE) | {emitter})
            ]
            pilot = min(possible)
            for mode, controller in (("base", None), ("pilot", pilot)):
                out[f"{m}/{emitter}/{mode}"] = acquire(
                    source, emitter, detector, controller
                )
    return out


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(run(), separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Three native orbits reproduced in eight continued windows.")
