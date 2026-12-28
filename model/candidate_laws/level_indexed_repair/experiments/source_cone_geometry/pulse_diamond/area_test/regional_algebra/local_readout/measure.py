"""Operate passive prefix reporters at 19 and 1079 in the original science probe."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from receiver import CUT, MASKS, MATERIAL, REPORTS, book, load  # noqa: E402

sys.path.insert(0, str(CUT))
from acquire import (  # noqa: E402
    Settlement,
    advance_reserved,
    grants,
    paid_words,
    prepare,
    reserve,
    settle,
)


def operate(clear, mode):
    starts = [26] * 11 + [144] * 10
    trial = reserve(clear, starts)
    advance_reserved(trial, starts, limit=0)
    pending = set(REPORTS)
    armed = {}
    while pending:
        assert not trial.settled
        advance_reserved(trial, limit=1)
        for h in tuple(pending):
            size, codes = REPORTS[h]
            offset = int(clear.debit[h] + clear.credit[h])
            fresh = trial.words(h)[offset:]
            if len(fresh) < size:
                continue
            # The native instrumentation runs between committed visits. Freeze
            # the detector input at its prefix even if that visit added more.
            prefix = bytes(int(w) & 7 for w in fresh[:size]).hex()
            armed[h] = {
                "freshEntries": len(fresh),
                "entry": offset + len(fresh),
                "credit": int(trial.credit[h]),
            }
            if mode != f"disable-{h}":
                trial.mask[h] |= codes[prefix]
            pending.remove(h)
    advance_reserved(trial)
    assert trial.settled
    return paid_words(clear, trial), armed


def run():
    raw = load(CUT / "nested_sources/books-202-1501.json.gz")
    original = load(MATERIAL / "paired-1501.json.gz")
    a = prepare(202, seed=1501, stock=4, reverse_priority=True)
    bank = Settlement(replace(a, mask=np.zeros_like(a.mask))).advance()
    out = {}
    for m in MASKS:
        clear = settle(bank, grants(m, raw["sourcePairs"], "location"))
        parent = book(paid_words(bank, clear))
        archive = book(raw["modes"]["location"]["runs"][str(m)]["words"])
        assert parent == {
            h: bytes(w & 7 for w in words) for h, words in archive.items()
        }
        for mode in ("on", "disable-19", "disable-1079") if m == 10 else ("on",):
            result, armed = operate(clear, mode)
            old = book(original[str(m)]["11+10"])
            now = book(result)
            assert now.keys() == old.keys() and all(
                bytes(w & 7 for w in row) == bytes(w & 7 for w in old[h])
                for h, row in now.items()
            )
            out[f"{m}/{mode}"] = {"words": result, "armed": armed}
        print(m, "native probes checked", flush=True)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    data = json.dumps(run(), separators=(",", ":"), sort_keys=True).encode()
    dest = HERE / "signals.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert data == gzip.decompress(dest.read_bytes())
