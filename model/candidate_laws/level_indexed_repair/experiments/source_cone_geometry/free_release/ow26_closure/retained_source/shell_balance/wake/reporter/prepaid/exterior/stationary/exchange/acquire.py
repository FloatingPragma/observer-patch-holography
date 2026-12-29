"""Fund the two direct transmitters after the prepaid source has settled."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
EXTERIOR = HERE.parents[1]
WAKE = run_path(str(EXTERIOR / "check.py"))["LAB"]
STATIONS = (124, 101)
MOUNTS = ((6, 6), (8, 4), (4, 8))


def acquire(width):
    rig = WAKE["LAB"]["RIG"]["prepare"](width)
    from continuation import advance_reserved, reserve
    from engine import Settlement

    mesh, loc = rig["mesh"], rig["loc"]
    a, b, c = rig["homes"]
    base, _ = rig["source_bank"]([a])
    hand = base.hand.copy()
    for h, turn in ((b, 1), (c, 1), (30, 2)):
        hand[loc(h)] = (int(hand[loc(h)]) + turn) % 3
    base = Settlement(
        replace(base.a, stock=base.stock.copy(), hand=hand, mask=base.mask.copy())
    ).advance()
    roster, losses = {}, set()
    shot = WAKE["LAB"]["instrument"](rig, roster, losses)
    original = json.loads(
        gzip.decompress((EXTERIOR.parent / "books.json.gz").read_bytes())
    )
    rows = {}
    for arm, donor in zip(("B", "C"), original["donors"], strict=True):
        rows[arm] = {}
        for n in range(4):
            bank, prefix = shot(base, donor, n, {})
            assert (
                prefix
                == original["rows"][str(donor)]["budgets"][str(n)]["shots"]["plain"]
            )
            row = {"before": WAKE["prices"](rig, roster, bank, (b, c))}
            for left, right in MOUNTS:
                funds = [loc(STATIONS[0])] * left + [loc(STATIONS[1])] * right
                paid = reserve(bank, funds)
                advance_reserved(paid, funds)
                assert paid.settled and paid.stock[mesh.sink] == bank.stock[mesh.sink]
                words = {}
                for ix in np.flatnonzero(
                    paid.credit + paid.debit != bank.credit + bank.debit
                ):
                    h = 2 * mesh.names[ix // 2] + int(ix % 2)
                    roster[str(h)] = WAKE["LAB"]["RIG"]["RIG"]["roster"](mesh, h)
                    origin = int(bank.credit[ix] + bank.debit[ix])
                    words[str(h)] = paid.words(ix)[origin:].tobytes().hex()
                row[f"{left}+{right}"] = {
                    "words": words,
                    "after": WAKE["prices"](rig, roster, paid, (b, c)),
                }
            rows[arm][str(n)] = row
    assert not losses
    return {"sources": [b, c], "stations": STATIONS, "roster": roster, "rows": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    result = acquire(14)
    assert result == acquire(18)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if args.record:
        pending = dest.with_suffix(".tmp")
        pending.write_bytes(gzip.compress(raw, mtime=0))
        pending.replace(dest)
    assert raw == gzip.decompress(dest.read_bytes())
    print("24 direct exchanges agree on both native Level 202 collars.")
