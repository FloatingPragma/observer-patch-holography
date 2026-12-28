"""Six one-packet enquiries to and from 564 on the original triangle funding."""

import argparse
from dataclasses import replace
import gzip
from importlib.util import module_from_spec, spec_from_file_location
import json

import numpy as np
from pathlib import Path

HERE = Path(__file__).resolve().parent
# The original single-packet adapter itself imports its parent's measure.py.
spec = spec_from_file_location("single_packet", HERE.parent / "measure.py")
meter = module_from_spec(spec)
spec.loader.exec_module(meter)


def run():
    raw = meter.load(meter.CUT / "nested_sources/books-202-1501.json.gz")
    frozen = meter.load(HERE.parent / "signals.json.gz")
    opening = meter.prepare(202, seed=1501, stock=4, reverse_priority=True)
    bank = meter.Settlement(
        replace(opening, mask=np.zeros_like(opening.mask))
    ).advance()
    lib = meter.apparatus()
    joint = meter.apparatus(HERE / "joint_tags.h")
    cuts = {**meter.CUTS, 564: (3976, 1987, 491)}
    cases = [(None, None)] + [pair for h in meter.CUTS for pair in ((h, 564), (564, h))]
    result = {}
    for setting in (10, 11):
        clear = meter.settle(
            bank, meter.grants(setting, raw["sourcePairs"], "location")
        )
        base = frozen[f"{setting}/blank"]
        blank = meter.book(base["words"])
        for caller, peer in cases:
            trial = meter.operate(lib, clear, caller, peer, cuts)
            words = meter.book(trial["words"])
            assert words.keys() == blank.keys()
            assert all(
                bytes(v & 7 for v in row) == blank[h] for h, row in words.items()
            )
            assert all(
                all(a[h] == b[str(h)] for h in meter.CUTS)
                for a, b in zip(trial["stops"], base["stops"], strict=True)
            )
            if caller is None:
                assert words == blank
            key = "blank" if caller is None else f"{caller}/{peer}"
            result[f"{setting}/{key}"] = trial
        for caller in cuts:
            result[f"{setting}/{caller}/together"] = meter.operate(
                joint, clear, caller, caller, cuts
            )
        print(setting, "eleven trials", flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    data = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "signals.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
