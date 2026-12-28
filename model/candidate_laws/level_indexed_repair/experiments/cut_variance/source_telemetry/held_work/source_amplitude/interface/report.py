"""Arm observer 15's report from its local book and settle the 16 source arms."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[3]
sys.path.insert(0, str(CUT))
from acquire import Settlement, advance_reserved, grants, paid_words, prepare, reserve

YES, NO = 8, 16


def acquire():
    original = json.loads(
        gzip.decompress((CUT / "books-202-1500.json.gz").read_bytes())
    )
    opening = prepare(202, seed=1500, stock=4, reverse_priority=True)
    root = Settlement(replace(opening, mask=opening.mask & np.uint8(7))).advance()
    for name, site in original["sites"].items():
        h = int(name)
        assert [int(root.credit[h]), int(root.debit[h])] == [
            site["credit"],
            site["debit"],
        ]
        assert (
            root.sent[h].tolist() == site["sent"] and int(root.hand[h]) == site["hand"]
        )
    root15 = int(root.credit[15] + root.debit[15])
    outgoing = root.near[15].tolist().index(30)
    results = {}
    for mask in range(16):
        deposits = grants(mask, original["sourcePairs"], "location")
        raw = original["modes"]["location"]["runs"][str(mask)]["words"]
        images = {}
        for mode in ("enabled", "inverted", "disabled"):
            bank = reserve(root, deposits)
            advance_reserved(bank, deposits, limit=1)
            while int(bank.credit[15] + bank.debit[15]) < root15 + 2:
                assert not bank.settled
                advance_reserved(bank, limit=1)
            assert bank.sent[15, outgoing] == root.sent[15, outgoing]
            assert not np.any(bank.mask & (YES | NO))
            seen = bank.words(15)[root15 : root15 + 2]
            answer = all((int(w) & 7) >= 3 for w in seen)
            if mode != "disabled":
                bank.mask[15] |= YES if answer != (mode == "inverted") else NO
            advance_reserved(bank)
            assert bank.settled
            images[mode] = paid_words(root, bank)
            assert images[mode].keys() == raw.keys()
            for name, suffix in images[mode].items():
                assert bytes(w & 63 for w in bytes.fromhex(suffix)) == bytes(
                    w & 63 for w in bytes.fromhex(raw[name])
                )
        results[str(mask)] = images
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    raw = json.dumps(acquire(), separators=(",", ":"), sort_keys=True).encode()
    dest = HERE / "report-books.json.gz"
    if args.write:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Verified all 48 report controls and projected journals on opening 1500.")
