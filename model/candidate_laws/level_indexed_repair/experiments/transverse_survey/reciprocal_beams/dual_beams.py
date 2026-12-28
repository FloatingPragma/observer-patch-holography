"""Illuminate the same chain in both directions in a single uninterrupted window."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path

import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from acquire_beams import (
    HERE,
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


def shoot(base, mode):
    callers = (6, 9)
    money = {g: 3 * PERIOD for g in callers}
    bank = reserve(base, money)
    start = checkpoint(bank)
    advance_reserved(bank, money, limit=0)
    region = set(INSIDE)
    sites = region | set(callers)
    near = {h: tuple(map(int, bank.near[h])) for h in sites}
    hands = {h: int(bank.hand[h]) for h in sites}
    actions = array("i")
    order = [6] * PERIOD + [9] * PERIOD if mode == "block" else list(callers) * PERIOD
    for g in order:
        for _ in range(3):
            h = g
            while True:
                actions.append(h)
                v = near[h][hands[h]]
                hands[h] = (hands[h] + 1) % 3
                if v not in region:
                    break
                h = v
    pay(bank, actions)
    assert all(bank.hand[h] == hands[h] for h in sites)
    assert all(base.stock[h] == bank.stock[h] == 1 for h in region)
    assert int(bank.stock.sum() - base.stock.sum()) == sum(money.values())
    return since(bank, start)


def run():
    packed = {}
    for seed in (1501, 1502):
        source = archive(seed)
        cold = Settlement(
            prepare(202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        for m in range(16):
            base = settle(
                cold, grants(m, [(0, 3), (2, 9), (4, 13), (6, 1)], "location")
            )
            assert (
                since(base, checkpoint(cold))
                == source["modes"]["location"]["runs"][str(m)]["words"]
            )
            packed[f"{seed}/{m}"] = {
                mode: shoot(base, mode) for mode in ("block", "alternate")
            }
    return packed


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opt = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "dual-books.json.gz"
    if opt.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both competition schedules replayed on 32 independent source clearings.")
