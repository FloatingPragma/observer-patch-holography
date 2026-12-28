"""Collect two matched return books at 47 while the two far observers change their loads."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from apparatus import CALLER, dose, key, permits, settings  # noqa: E402

sys.path.insert(0, str(HERE.parents[1]))
from acquire_beams import (  # noqa: E402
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


def expose(source, near, left, right):
    limits = {26: near, 30: near, 13: left, 51: right}
    n = dose(near, left, right)
    grants_at = {CALLER: 6 * n}
    bank = reserve(source, grants_at)
    before = checkpoint(bank)
    advance_reserved(bank, grants_at, limit=0)
    hands = {h: int(bank.hand[h]) for h in (*limits, CALLER)}
    peers = {h: tuple(map(int, bank.near[h])) for h in hands}
    seen = Counter()
    result = []
    for _ in range(2):
        actions = array("i")
        for _ in range(3 * n):
            h = CALLER
            while True:
                actions.append(h)
                dest = peers[h][hands[h]]
                hands[h] = (hands[h] + 1) % 3
                if dest not in limits:
                    break
                seen[dest] += 1
                if not permits(seen[dest], limits[dest]):
                    break
                h = dest
        pay(bank, actions)
        assert all(int(bank.hand[h]) == value for h, value in hands.items())
        result.append(since(bank, before))
        before = checkpoint(bank)
    assert int(bank.stock.sum() - source.stock.sum()) == 6 * n
    return result


def acquire():
    records = {}
    pairs = [(0, 3), (2, 9), (4, 13), (6, 1)]
    for opening in (1501, 1502):
        prior = archive(opening)
        cold = Settlement(
            prepare(202, seed=opening, stock=4, reverse_priority=True)
        ).advance()
        for mask in range(16):
            source = settle(cold, grants(mask, pairs, "location"))
            assert (
                since(source, checkpoint(cold))
                == prior["modes"]["location"]["runs"][str(mask)]["words"]
            )
            records[f"{opening}/{mask}"] = {
                key(*setting): expose(source, *setting) for setting in settings()
            }
    return records


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opts = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if opts.record:
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("384 paired-load acquisitions reproduced on 32 bounded source preparations.")
