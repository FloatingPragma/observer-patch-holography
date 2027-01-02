"""New two-mark launches at matched exterior preparations, bounded 202."""

from argparse import ArgumentParser
from copy import deepcopy
from dataclasses import replace
import gzip
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "read.py"))
R = P["R"]
load = R["load"]


def stripped(records):
    return {
        h: bytes(v & 231 for v in bytes.fromhex(s)).hex() for h, s in records.items()
    }


def acquire():
    law = run_path(str(R["CUT"] / "acquire.py"))
    src = load(R["FRESH"] / "books.json.gz")["1520"]["arms"]
    enrolled = load(HERE.parent / "all.json.gz")["1520"]
    prefix = load(HERE.parents[1] / "prior-1520.json.gz")
    raw = law["prepare"](202, seed=1520, stock=4, reverse_priority=True)
    warm = law["Settlement"](replace(raw, mask=raw.mask & np.uint8(28))).advance()
    assert warm.settled
    assert P["PRE"]["ledger"](warm) == {
        h: f"{int(v, 16) & 231:02x}" for h, v in prefix.items()
    }
    starts = sorted(map(int, enrolled["1/3"]))
    assert len(starts) == 40
    reserved = law["reserve"](warm, [3, 9, 4, *starts])
    result = {}
    for key, other in (("1/3", 9), ("2/3", 4)):
        bank = deepcopy(reserved)
        law["advance_reserved"](bank, [3, other])
        assert bank.settled and (bank.stock[bank.a.active] == 1).all()
        assert law["paid_words"](warm, bank) == stripped(src[key]["source"])
        assert not np.any(bank.mask & 3)
        result[key] = {}
        for u in starts:
            modes = ("tags", "reverse", "swap", "silent") if u == 95 else ("tags",)
            panel = {}
            for mode in modes:
                child = deepcopy(bank)
                if mode != "silent":
                    for h, bit in ((45, 1), (93, 2)):
                        child.mask[h] |= 3 - bit if mode == "swap" else bit
                law["advance_reserved"](child, [u], reverse=mode == "reverse")
                assert child.settled and (child.stock[child.a.active] == 1).all()
                words = law["paid_words"](bank, child)
                assert stripped(words) == stripped(enrolled[key][str(u)])
                panel[mode] = words
            result[key][str(u)] = panel
        print("Verified", key, flush=True)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opts = parser.parse_args()
    path = HERE / "marks.json.gz"
    data = P["PRE"]["raw"](acquire())
    if opts.record:
        path.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
