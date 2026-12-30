"""Retain both the issuing observer and the first exterior receipt on each release."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
ORDERS = {
    "archived": ((2, 5, 2, 5, 2, 2), 300),
    "grouped": ((2, 2, 2, 2, 5, 5), 300),
    "alternate": ((2, 5), 828),
}


def observe(
    base, active, quiet, ring, drive, layers, loc, reg, words, clock, bids, send
):
    from continuation import advance_reserved, reserve

    if str(ring[2]) not in drive:
        return {}  # bypass never reaches this ring home
    screen = set(layers[0])
    homes = set(ring) | screen
    empty = reserve(active, [])
    for h in (ring[1], ring[4]):
        BASE["OPT"]["RET"](empty, loc(h))
    loaded = reserve(empty, [loc(ring[1]), loc(ring[4])])
    advance_reserved(loaded, [loc(ring[1]), loc(ring[4])])
    assert not words(empty, loaded)
    output = {}
    for name, (ordering, n) in ORDERS.items():
        train = [ring[ordering[i % len(ordering)]] for i in range(n)]
        data = {}
        for arm, opening in (("early", loaded), ("blank", empty)):
            bank = reserve(opening, Counter(loc(h) for h in train))
            shots = []
            for payer in train:
                before = {h: sum(clock(bank, h)) for h in homes}
                advance_reserved(bank, [loc(payer)], limit=0)
                detected = None
                while not bank.settled:
                    bank.advance(limit=1)
                    found = [h for h in screen if sum(clock(bank, h)) > before[h]]
                    if found:
                        (detected,) = found
                        BASE["OPT"]["RET"](bank, loc(detected))
                        bank.advance()
                        break
                assert bank.settled
                changes = {
                    str(h): bytes(bank.words(loc(h))[before[h] :]).hex()
                    for h in homes
                    if sum(clock(bank, h)) > before[h]
                }
                shots.append((payer, detected, changes))
            data[arm] = shots
        output[name] = data
    return output


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {}
    for width in (14, 18):
        box = BASE["MOUNT"]["capture"](width, readout=observe)
        assert not box["trials"]["bypass"]
        data[str(width)] = box["trials"]["ring"]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(
        "Emitter-labelled acquisitions reproduced for all three trains on both collars."
    )
