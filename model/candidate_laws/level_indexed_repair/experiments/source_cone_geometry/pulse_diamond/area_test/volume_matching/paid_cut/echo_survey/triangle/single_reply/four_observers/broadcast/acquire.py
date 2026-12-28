"""Enrol four independent first issues on the existing four-observer preparation."""

import argparse
import ctypes as C
from dataclasses import replace
import gzip
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
spec = spec_from_file_location("single_packet", HERE.parents[1] / "measure.py")
meter = module_from_spec(spec)
spec.loader.exec_module(meter)


def run():
    source = meter.load(meter.CUT / "nested_sources/books-202-1501.json.gz")
    opening = meter.prepare(202, seed=1501, stock=4, reverse_priority=True)
    bank = meter.Settlement(
        replace(opening, mask=np.zeros_like(opening.mask))
    ).advance()
    lib = meter.apparatus(HERE / "broadcast.h")
    lib.enrol.argtypes = [C.c_int, C.c_int, C.c_int, C.c_int64, C.c_int]
    lib.enrol.restype = None
    cuts = {**meter.CUTS, 564: (3976, 1987, 491)}
    trials = {}
    for setting in (10, 11):
        clear = meter.settle(
            bank, meter.grants(setting, source["sourcePairs"], "location")
        )
        for enabled in (15, 14, 13, 11, 7, 0):
            for i, home in enumerate(sorted(cuts)):
                entry, _, payer = cuts[home]
                lib.enrol(i, home, payer, entry, bool(enabled & (1 << i)))
            trials[f"{setting}/{enabled}"] = meter.operate(lib, clear, None, None, cuts)
        print(setting, "six broadcast trials", flush=True)
    return trials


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
