"""Acquire masked-source tests with the original bounded Level 202 service."""

import argparse
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import dual_beams  # noqa: E402
from acquire_beams import (  # noqa: E402
    PERIOD, Settlement, advance_reserved, archive, checkpoint, grants, pay,
    prepare, reserve, settle, since,
)

SOURCES = ((0, 3), (2, 9), (4, 13), (6, 1))
ARM = (4, 15, 30, 47)


def scan(base, depth, mode, side=()):
    """Only the mounting chooses which legal request to serve next."""
    inside = {1, 2, *ARM[:depth]}
    assert all(base.stock[h] == 1 for h in inside)
    funding = {6: 6 * PERIOD, 9: 6 * PERIOD}
    if mode == "extra":
        side = (13,)
    for h, n in Counter(side).items():
        funding[h] = 3 * n
    shot = reserve(base, funding)
    start = checkpoint(shot)
    advance_reserved(shot, funding, limit=0)
    # The scheduler follows each outlet. The native kernel writes the tickets.
    hand = {h: int(shot.hand[h]) for h in inside | funding.keys()}
    queue = array("i")

    def turn(emitter):
        for _ in range(3):
            home = emitter
            while True:
                queue.append(home)
                side = hand[home]
                hand[home] = (side + 1) % 3
                home = int(shot.near[home, side])
                if home not in inside:
                    break

    order = [6] * PERIOD + [9] * PERIOD if mode == "block" else [6, 9] * PERIOD
    for half in range(2):
        if half and side:
            pay(shot, queue)
            cut = checkpoint(shot)
            for h in side:
                turn(h)
            pay(shot, queue)
            end = checkpoint(shot)
        for h in order:
            turn(h)
    pay(shot, queue)
    assert all(shot.hand[h] == hand[h] for h in hand)
    assert all(shot.stock[h] == 1 for h in inside)
    assert int(shot.stock.sum() - base.stock.sum()) == sum(funding.values())
    words = since(shot, start)
    if mode != "extra" and side:
        return dict(words=words, cuts={
            str(h): [int(cut[h] - start[h]), int(end[h] - start[h])]
            for h in (1, 4, 15, 30)
        })
    return words


def sources():
    for seed in (1509, 1510):
        for mode in ("alternate", "block"):
            menus = [(), (28,), (51,), (70,), (28, 28, 51, 70), (70, 51, 28, 28)]
            menus.extend((70,) * n for n in (3, 8, 21, 55, 1155))
            if seed == 1509 and mode == "alternate":
                menus.append((70,) * 9240)
            for k, side in enumerate(menus):
                yield f"{seed}/{mode}/{k}", seed, mode, side


def run():
    ports = archive(1501)["sites"]
    original = json.loads(gzip.decompress((HERE.parent / "dual-books.json.gz").read_bytes()))
    assert dual_beams.run() == original
    transfer, forecast = {}, {}
    for seed in (1499, 1500, 1503, 1504, 1505, 1506, 1507, 1508):
        cold = Settlement(prepare(202, seed=seed, stock=4, reverse_priority=True)).advance()
        assert cold.settled
        for key, site in ports.items():
            assert cold.near[int(key)].tolist() == site["near"]
            assert cold.priority[int(key)].tolist() == site["priority"]
        for mask in range(16) if seed < 1505 else (0, 15):
            base = settle(cold, grants(mask, SOURCES, "location"))
            if seed < 1505:
                transfer[f"{seed}/{mask}"] = dual_beams.shoot(base, "alternate")
                continue
            for depth in (2, 3, 4):
                for mode in ("alternate", "block", "extra"):
                    if mode == "extra" and depth != 3:
                        continue
                    forecast[f"{seed}/{mask}/{depth}/{mode}"] = scan(base, depth, mode)
    shifts = {}
    previous = None
    for name, seed, mode, side in sources():
        if seed != previous:
            cold = Settlement(prepare(202, seed=seed, stock=4, reverse_priority=True)).advance()
            assert cold.settled
            for key, site in ports.items():
                assert cold.near[int(key)].tolist() == site["near"]
                assert cold.priority[int(key)].tolist() == site["priority"]
            base = settle(cold, grants(0, SOURCES, "location"))
            previous = seed
        shifts[name] = scan(base, 4, mode, side)
    return dict(transfer=transfer, forecast=forecast, shifts=shifts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    data = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "clock-books.json.gz"
    if args.record:
        file.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(file.read_bytes()) == data
    print("Both opening surveys and the new clock experiments reproduced.")
