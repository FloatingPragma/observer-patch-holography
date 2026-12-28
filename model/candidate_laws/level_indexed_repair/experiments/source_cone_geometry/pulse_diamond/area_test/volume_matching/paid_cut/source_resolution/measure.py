"""Enable each subset of three reporters using one common packet symbol."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire_cut import (  # noqa: E402
    CUT,
    CUT_REPORTS,
    Settlement,
    book,
    grants,
    load,
    operate,
    prepare,
    settle,
)


def measure():
    data = load(CUT / "nested_sources/books-202-1501.json.gz")
    coloured = load(HERE.parent / "signals-first.json.gz")
    opening = prepare(202, seed=1501, stock=4, reverse_priority=True)
    bank = Settlement(replace(opening, mask=np.zeros_like(opening.mask))).advance()
    out = {}
    for m in (10, 11):
        clear = settle(bank, grants(m, data["sourcePairs"], "location"))
        reference = coloured[f"{m}/434"]
        original = book(reference["words"])
        for subset in range(8):
            codes = {h: int(bool(subset & row[3])) for h, row in CUT_REPORTS.items()}
            words, triggers = operate(clear, data["sites"], 434, True, wire_codes=codes)
            now = book(words)
            assert triggers == {int(k): v for k, v in reference["armed"].items()}
            assert now.keys() == original.keys()
            # Every bit in every paid word is checked on the independent native run.
            for h, history in now.items():
                assert history == bytes(
                    (w & 7) | (int(bool((w >> 3) & subset)) << 3) for w in original[h]
                )
            out[f"{m}/{subset}"] = words
        print(f"Placement {m}: eight native one-colour trials", flush=True)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("verification requires assertions")
    data = json.dumps(measure(), sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "books.json.gz"
    if args.record:
        p.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(p.read_bytes()) == data
