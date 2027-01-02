"""Reproduce the eight-reader table or the ten-reader ring with paired books."""

import argparse
from itertools import product
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "collect.py"))
C = LAB["C"]
PAIRS = tuple(product((6, 12, 4, 22), (3, 9, 21, 17)))


def survey(flip, reverse, frozen, seed, pairs):
    bank, base = C["start"](seed, flip, reverse)
    turns = C["meter"](base["purchase"]["tape"])
    found = C["INVERSE"]["forecast"](turns, C["INPUT"])
    assert found == frozen
    amount = [3+6*(3-len(row)) for row in found["graph"]]
    _, pulse = C["stage"](bank, amount, reverse, C["WORKERS"])
    readers = [LAB["paired"](seed, flip, reverse, base, [dict(grants=amount)], [pulse], *pair)
               for pair in pairs]
    return dict(base=base, run=dict(seed=seed, flip=flip, pressure=6,
                                    pulses=[pulse], readers=readers))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create a missing archive")
    parser.add_argument("--ring", action="store_true", help="test ten readers at 63455")
    args = parser.parse_args()
    name, seed, pairs = "pairs", 63454, PAIRS
    if args.ring:
        name, seed = "ring", 63455
        pairs = tuple(product((2, 20, 12, 6, 22), (7, 23, 3, 21, 13)))
    frozen = json.loads(lzma.decompress((HERE / "forecast.json.xz").read_bytes()))
    data = []
    for flip in (False, True):
        item = survey(flip, False, frozen, seed, pairs)
        assert item == survey(flip, True, frozen, seed, pairs)
        data.append(item)
        print(flip, len(item["run"]["readers"]), flush=True)
    C["save"](name, data, args.record)
