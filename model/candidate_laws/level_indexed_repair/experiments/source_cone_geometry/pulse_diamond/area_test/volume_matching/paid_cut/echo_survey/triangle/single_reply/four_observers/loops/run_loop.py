"""Run both addressed three-leg itineraries from observer 312's one launch."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from importlib.util import spec_from_file_location, module_from_spec

import numpy as np

HERE = Path(__file__).resolve().parent
spec = spec_from_file_location("four_packet", HERE.parent / "acquire.py")
four = module_from_spec(spec)
spec.loader.exec_module(four)
meter = four.meter


def run():
    lib = meter.apparatus(HERE / "loop_tags.h")
    raw = meter.load(meter.CUT / "nested_sources/books-202-1501.json.gz")
    frozen = meter.load(HERE.parent / "signals.json.gz")
    opening = meter.prepare(202, seed=1501, stock=4, reverse_priority=True)
    bank = meter.Settlement(
        replace(opening, mask=np.zeros_like(opening.mask))
    ).advance()
    out = {}
    for m in (10, 11):
        clear = meter.settle(bank, meter.grants(m, raw["sourcePairs"], "location"))
        ref = meter.book(frozen[f"{m}/blank"]["words"])
        for d in range(15):
            # Pass the two-bit orientation mask in the adapter's second argument.
            lib.instrument(312 if d else -1, d, 259, 4076)
            trial = meter.reserve(clear, [h for batch in meter.BATCHES for h in batch])
            view = meter.View(*(getattr(trial, k).ctypes.data for k in meter.FIELDS))
            for batch in meter.BATCHES:
                meter.advance_reserved(trial, batch, limit=0)
                assert (
                    lib.advance(
                        meter.C.byref(view),
                        trial.a.sink,
                        trial.a.bea,
                        trial.front.shape[1],
                        0,
                        -1,
                    )
                    == 0
                )
                assert trial.settled
            payload = meter.paid_words(clear, trial)
            words = meter.book(payload)
            assert words.keys() == ref.keys()
            assert all(bytes(w & 7 for w in row) == ref[h] for h, row in words.items())
            if not d:
                assert words == ref
            out[f"{m}/{d}"] = payload
        print(m, "fifteen timing trials", flush=True)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("enable assertions")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "loops.json.gz"
    if args.record:
        p.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
