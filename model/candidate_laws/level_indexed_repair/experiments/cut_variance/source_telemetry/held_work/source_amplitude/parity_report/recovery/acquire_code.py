"""Transmit regional parity and two optional source witnesses through ordinary services."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire_reports import (
    A,
    B,
    CUT,
    Settlement,
    advance_reserved,
    checkpoint,
    grants,
    pay,
    prepare,
    reserve,
    settle,
    since,
    transfers_at,
    tree,
)

ROOTS = ((A, 15, 30), (B, 30, 15))
LEAVES = (0, 2, 4, 6)


def source_bit(bank, home, start):
    entries = bank.words(home)[:start] & 7
    receipts = int((entries >= 3).sum())
    bit = len(entries) - 2 * receipts - 3
    assert bit in (0, 1)
    return bit


def transmit(source, extras):
    # Each of the two windows can spend up to six units per home.
    # The two roots also receive one unit to mark their local closing entries.
    homes = A | B
    budget = {h: 12 + int(h in (15, 30)) for h in homes}
    bank = reserve(source, budget)
    opening = checkpoint(bank)
    frames = []
    for window in (0, 1):
        start = checkpoint(bank)
        advance_reserved(bank, {h: 6 for h in homes}, limit=0)
        for region, root, _ in ROOTS:
            children, order = tree(bank.near, region, root)
            for h in order:
                value = 0
                if h in (LEAVES if window == 0 else extras):
                    value = source_bit(bank, h, opening[h])
                for child in children[h]:
                    _, arrivals = transfers_at(bank, h, child, start[h])
                    assert arrivals in (1, 2)
                    value += arrivals - 1
                pay(bank, array("i", [h]) * (3 * (1 + value % 2)))
        frames.append(since(bank, start))
    advance_reserved(bank, [15, 30], limit=0)
    assert not bank.remaining
    assert int(bank.stock.sum() - source.stock.sum()) == sum(budget.values()) == 278
    marks = {}
    for h in (15, 30):
        changes = []
        for (home, version), deposits in sorted(bank.funding_log.items()):
            if h == home:
                old = source.funding_log.get((home, version), [])
                changes.extend([version] * (len(deposits) - len(old)))
        assert len(changes) == 3
        marks[str(h)] = changes
    return dict(frames=frames, marks=marks)


def run():
    rows = {}
    for seed in (1499, 1500, 1501):
        d = CUT / ("nested_sources" if seed == 1501 else "")
        old = json.loads(
            gzip.decompress((d / f"books-202-{seed}.json.gz").read_bytes())
        )
        cold = Settlement(
            prepare(202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        for m in range(16):
            source = settle(cold, grants(m, old["sourcePairs"], "location"))
            assert (
                since(source, checkpoint(cold))
                == old["modes"]["location"]["runs"][str(m)]["words"]
            )
            rows[f"{seed}/{m}"] = {
                key: transmit(source, extra)
                for key, extra in (("both", (4, 0)), ("only4", (4,)), ("blank", ()))
            }
    return rows


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    options = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if options.record:
        archive.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("All 144 native exchanges match both local windows.")
