"""Release three real deposits without further services scheduled by the laboratory."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
JUNCTION = runpy.run_path(str(HERE.parents[1] / "confinement/junction/acquire.py"))
LAB = JUNCTION["LAB"]
PATHS = ((5, 0, 3, 6, 9, 4), (5, 16, 19, 10, 1, 4), (5, 8, 25, 26, 17, 4))


def withdraw(parent, station):
    trial = LAB["reserve"](parent, {})
    before = trial.credit + trial.debit
    for _ in range(4):
        status = LAB["mounted"](trial, station)
        if status == 8:
            return LAB["records"](trial, before)
        if status:
            raise RuntimeError((station, status))
    raise RuntimeError("Exceeded available three-unit source")


def run(reverse):
    geometry = LAB["prepare"](
        0, placement=1, seed=1879, stock=1, reverse_priority=reverse
    )
    doors = LAB["station_map"](geometry)
    banks = {}
    for mask in range(8):
        hands, stock = geometry.hand.copy(), geometry.stock.copy()
        for branch, path in enumerate(PATHS):
            first = path[1]
            hands[first] = doors[first].index(5)
            assert doors[first][(hands[first] + 1) % 3] == path[2]
            for u, v in zip(path[2:], path[3:]):
                hands[u] = doors[u].index(v)
            stock[path[2]] = int(bool(mask & (1 << branch)))
        base = LAB["Settlement"](
            replace(geometry, hand=hands, stock=stock, mask=geometry.mask * 0)
        )
        base.advance()
        assert not (base.credit + base.debit).any()
        for label, sources in (("three", [0, 16, 8]), ("blank", [])):
            bank = JUNCTION["funded"](base, dict.fromkeys(sources, 1))
            for src in sources:
                LAB["pay"](bank, src)
            preparation = LAB["records"](bank, base.credit + base.debit)
            at_gate = withdraw(bank, 5)
            start = bank.credit + bank.debit
            # Funding opens the release without any remaining external inputs.
            # If the blank is already clear both windows stay empty.
            while not bank.settled and bank.credit[4] == 0:
                bank.advance(limit=1, reverse=reverse)
            arrived = LAB["records"](bank, start)
            at_receiver = withdraw(bank, 4)
            at_stop = bank.credit + bank.debit
            bank.advance(reverse=reverse)
            after = LAB["records"](bank, at_stop)
            banks[f"{mask}/{label}"] = {
                "prepare": preparation,
                "at5": at_gate,
                "release": arrived,
                "at4": at_receiver,
                "after": after,
                "final4": withdraw(bank, 4),
            }
    return banks


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(
        {k: run(k == "reversed") for k in ("ordinary", "reversed")},
        separators=(",", ":"),
        sort_keys=True,
    ).encode()
    out = HERE / "books.json.gz"
    if args.record:
        out.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(
        "32 unconstrained releases or blanks reproduced, with independent payable-work assays."
    )
