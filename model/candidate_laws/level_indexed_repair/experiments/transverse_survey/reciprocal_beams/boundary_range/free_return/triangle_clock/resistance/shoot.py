"""Measure local return work from each ring home and catcher on native clearances."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BOUNDARY = HERE.parents[2]
sys.path.insert(0, str(BOUNDARY / "six_receivers"))
from acquire_modes import (  # noqa: E402
    GATES,
    RING,
    SWITCHES,
    Settlement,
    advance_reserved,
    archive,
    checkpoint,
    grants,
    prepare,
    reserve,
    settle,
    since,
)

DOSES = (8, 64, 512)
CASES = ((1501, (0,)), (1502, (0, 3)))


def acquire(cases=CASES):
    records = {}
    homes = RING + GATES
    for opening, placements in cases:
        original = archive(opening)
        cold = Settlement(
            prepare(202, seed=opening, stock=4, reverse_priority=True)
        ).advance()
        ids = np.flatnonzero(cold.a.active)
        witnesses = sorted(set(homes).union(*(cold.near[h] for h in homes)))
        for mask in placements:
            source = settle(cold, grants(mask, SWITCHES, "location"))
            assert (
                since(source, checkpoint(cold))
                == original["modes"]["location"]["runs"][str(mask)]["words"]
            )
            saved = {}
            for donor in homes:
                bank = reserve(source, {donor: DOSES[-1]})
                last = 0
                marks = checkpoint(source)
                responses = {}
                for amount in DOSES:
                    advance_reserved(bank, {donor: amount - last})
                    # Remaining reservations describe future admissions only.
                    assert np.all(bank.stock[ids] == source.stock[ids])
                    assert (
                        bank.stock[bank.a.sink] - source.stock[source.a.sink] == amount
                    )
                    paid = bank.debit[ids] - source.debit[ids]
                    assert paid.min() >= 0 and paid.max() < 2**16
                    words = {
                        str(h): bank.words(h)[marks[h] :].tobytes().hex()
                        for h in witnesses
                    }
                    responses[str(amount)] = dict(
                        words=words, issuesU16LE=paid.astype("<u2").tobytes().hex()
                    )
                    marks = checkpoint(bank)
                    last = amount
                assert bank.settled and not bank.remaining
                saved[str(donor)] = responses
            records[f"{opening}/{mask}"] = saved
    return records


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    path = HERE / "measured-books.json.gz"
    raw = json.dumps(acquire(), separators=(",", ":"), sort_keys=True).encode()
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "Twelve donors and all twelve local clock books reproduced across 108 cleared doses."
    )
