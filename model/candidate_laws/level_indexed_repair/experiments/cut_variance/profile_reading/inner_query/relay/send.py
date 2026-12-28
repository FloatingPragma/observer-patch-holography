"""Replay 19's local reporting instrument during the unchanged query at 0."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from measure import MASKS, Settlement, grants, paid_words, prepare, settle, source_data  # noqa: E402
from acquire import advance_reserved, reserve  # noqa: E402


def report(clear, mode):
    funding = [0] * 32
    run = reserve(clear, funding)
    advance_reserved(run, funding, limit=0)
    base = int(clear.debit[19] + clear.credit[19])
    while not run.settled and int(run.debit[19] + run.credit[19]) - base < 30:
        advance_reserved(run, limit=1)
    fresh = run.words(19)[base:]
    arming = None
    if len(fresh) >= 30:
        op = int(fresh[29]) & 7
        value = {2: 1, 5: 2}.get(op, 3)
        if mode == "swap" and value < 3:
            value = 3 - value
        if mode != "disabled":
            run.mask[19] |= value
        arming = {
            "freshEntries": len(fresh),
            "entry": base + len(fresh),
            "credit": int(run.credit[19]),
        }
    advance_reserved(run)
    assert run.settled
    return {"armed": arming, "words": paid_words(clear, run)}


def run():
    out = {}
    for seed in (1501, 1499, 1500):
        old = source_data(seed)
        a = prepare(202, seed=seed, stock=4, reverse_priority=True)
        # Leave the other three ordinary mark channels intact.
        bank = Settlement(replace(a, mask=a.mask & np.uint8(28))).advance()
        for m in MASKS:
            clear = settle(bank, grants(m, old["sourcePairs"], "location"))
            base = paid_words(bank, clear)
            orig = old["modes"]["location"]["runs"][str(m)]["words"]
            assert base.keys() == orig.keys()
            assert all(
                bytes.fromhex(row) == bytes(w & ~24 for w in bytes.fromhex(orig[h]))
                for h, row in base.items()
            )
            modes = ["on"]
            if seed == 1501:
                modes.append("disabled")
                if m in (8, 12):
                    modes.append("swap")
            for mode in modes:
                out[f"{seed}/{m}/{mode}"] = report(clear, mode)
        print(f"{seed}: all query arms replayed", flush=True)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    a = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "native.json.gz"
    if a.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert raw == gzip.decompress(dest.read_bytes())
