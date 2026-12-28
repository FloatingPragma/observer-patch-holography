"""Mark successive issues through one door on otherwise identical native preparations."""

import argparse
import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from measure import (  # noqa: E402
    CUT,
    MATERIAL,
    FIELDS,
    Settlement,
    View,
    advance_reserved,
    book,
    grants,
    load,
    paid_words,
    prepare,
    reserve,
    settle,
    ticket_meter,
)


def acquire():
    native = load(CUT / "nested_sources/books-202-1501.json.gz")
    old = load(MATERIAL / "paired-1501.json.gz")
    singles = load(HERE.parent / "signals.json.gz")
    init = prepare(202, seed=1501, stock=4, reverse_priority=True)
    cold = Settlement(replace(init, mask=np.zeros_like(init.mask))).advance()
    lib = ticket_meter()
    starts = [26] * 11 + [144] * 10
    results = {}
    for placement in (10, 11):
        clear = settle(cold, grants(placement, native["sourcePairs"], "location"))
        original = book(old[str(placement)]["11+10"])
        for door, a, b in ((-1, -1, -1), (0, 688, 690), (1, 688, 689), (2, 689, 690)):
            for reverse in (0, 1) if door >= 0 else (0,):
                trial = reserve(clear, starts)
                advance_reserved(trial, starts, limit=0)
                lib.select_ticket(door, a)
                lib.select_train(b - a + 1, reverse)
                args = View(*(getattr(trial, k).ctypes.data for k in FIELDS))
                assert (
                    lib.advance(
                        ctypes.byref(args),
                        trial.a.sink,
                        trial.a.bea,
                        trial.front.shape[1],
                        0,
                        -1,
                    )
                    == 0
                    and trial.settled
                )
                output = paid_words(clear, trial)
                words = book(output)
                assert words.keys() == original.keys()
                for h, row in words.items():
                    assert bytes(w & 7 for w in row) == bytes(
                        w & 7 for w in original[h]
                    )
                if door >= 0:
                    for ordinal in range(a, b + 1):
                        flag = 1 << (b - ordinal if reverse else ordinal - a)
                        single = book(singles[f"{placement}/{door}/{ordinal}"])
                        assert words.keys() == single.keys()
                        for h, row in words.items():
                            assert all(
                                bool(x >> 3 & flag) == bool(y >> 3)
                                for x, y in zip(row, single[h], strict=True)
                            )
                else:
                    assert all(not (w >> 3) for row in words.values() for w in row)
                results[f"{placement}/{door}/{reverse}"] = output
    return results


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    opts = cli.parse_args()
    if not __debug__:
        cli.error("verification requires assertions")
    path = HERE / "trains.json.gz"
    wire = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    if opts.record:
        path.write_bytes(gzip.compress(wire, mtime=0))
    assert wire == gzip.decompress(path.read_bytes())
