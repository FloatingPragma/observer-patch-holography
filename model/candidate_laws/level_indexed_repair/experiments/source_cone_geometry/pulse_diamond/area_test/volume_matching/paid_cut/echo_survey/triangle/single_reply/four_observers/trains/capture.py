"""Replay joint and isolated stop-and-wait calls with the native paid service."""

import argparse
import ctypes as C
from dataclasses import replace
import lzma
from importlib.util import module_from_spec, spec_from_file_location
from itertools import permutations
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
spec = spec_from_file_location("single_packet", HERE.parents[1] / "measure.py")
meter = module_from_spec(spec)
spec.loader.exec_module(meter)
CUTS = {**meter.CUTS, 564: (3976, 1987, 491)}
LINES = list(permutations(sorted(CUTS), 2))


def capture(lib, clear, blank, lines, stop=63, reverse=0, paired=0, extra=0):
    assert 0 < len(lines) <= 12 and 1 <= stop <= 63 and paired in (0, 1, 2)
    assert not extra or len(lines) == 1
    batches = meter.BATCHES + [list(meter.CUTS)] * extra
    trial = meter.reserve(clear, [v for batch in batches for v in batch])
    sink = trial.a.sink
    heard = np.zeros((sink, len(lines)), dtype=np.uint8)
    offers = np.zeros((3 * sink, len(lines)), dtype=np.uint8)
    tags = np.zeros((trial.tape.size, len(lines)), dtype=np.uint8)
    waits = np.zeros_like(heard)
    lib.mount(heard.ctypes.data, offers.ctypes.data, tags.ctypes.data, waits.ctypes.data, stop, paired)
    for h, k in lines:
        entry, _, payer = CUTS[h]
        lib.instrument(h, k, payer, int(clear.credit[h]) + 9 if paired else entry)
    view = meter.View(*(getattr(trial, name).ctypes.data for name in meter.FIELDS))
    ends = []
    for i, batch in enumerate(batches):
        meter.advance_reserved(trial, batch, limit=0)
        assert lib.advance(
            C.byref(view), sink, trial.a.bea, trial.front.shape[1], reverse, -1
        ) == 0
        assert trial.settled
        if i >= len(meter.BATCHES):
            ends.append(int(trial.debit[312] + trial.credit[312]))
        else:
            for h in CUTS:
                expected = blank["stops"][i][str(h)]
                assert expected == [trial.debit[h] + trial.credit[h], trial.credit[h]]
            if i + 1 == len(meter.BATCHES):
                assert meter.paid_words(clear, trial) == blank["words"]
    words = meter.book(meter.paid_words(clear, trial))
    start = trial.start[:sink] + clear.credit[:sink] + clear.debit[:sink]
    paid = np.concatenate([tags[start[h]:start[h] + len(words[h])] for h in sorted(words)])
    if extra:
        return dict(ends=ends, words=meter.paid_words(clear, trial), tags=paid.tobytes().hex())
    return {f"{h}/{k}": paid[:, j].tobytes().hex() for j, (h, k) in enumerate(lines)}


def opening(seed):
    a = meter.prepare(202, seed=seed, stock=4, reverse_priority=True)
    bank = meter.Settlement(replace(a, mask=np.zeros_like(a.mask))).advance()
    for row in bank.near[:a.sink]:
        working = [v for v in row if v != a.sink]
        assert len(set(working)) == len(working)
    return bank


def run(held):
    lib_blank = meter.apparatus()
    lib = meter.apparatus(HERE / "train.h")
    lib.mount.argtypes = [C.c_void_p] * 4 + [C.c_int] * 2
    lib.mount.restype = None
    data = {}
    baseline = meter.load(HERE.parent / "signals.json.gz")
    for seed in ((1502,) if held else (1501, 1499, 1500)):
        root = meter.CUT / "nested_sources" if seed == 1501 else meter.CUT
        if held:
            # Load the same upstream source generator as the original survey.
            from acquire import acquire

            raw = acquire(202, seed)
            data["source"] = {k: raw[k] for k in ("sites", "sourcePairs", "modes")}
            del data["source"]["modes"]["present"]
        else:
            raw = meter.load(root / f"books-202-{seed}.json.gz")
        bank = opening(seed)
        for m in range(16):
            clear = meter.settle(bank, meter.grants(m, raw["sourcePairs"], "location"))
            source = meter.book(raw["modes"]["location"]["runs"][str(m)]["words"])
            assert meter.book(meter.paid_words(bank, clear)) == {
                h: bytes(w & 7 for w in row) for h, row in source.items()
            }
            row = data[f"{seed}/{m}"] = {}
            discovery = seed == 1501 and m in (10, 11)
            if discovery:
                blank = baseline[f"{m}/blank"]
                joint = capture(lib, clear, blank, LINES)
                assert joint == capture(lib, clear, blank, LINES, reverse=1)
                for h, k in LINES:
                    key = f"{h}/{k}"
                    assert capture(lib, clear, blank, [(h, k)]) == {key: joint[key]}
                row["joint"] = joint
                row["mute"] = capture(lib, clear, blank, LINES, stop=2)
            else:
                trial = meter.operate(lib_blank, clear, None, None, CUTS)
                blank = {"words": trial["words"], "stops": [
                    {str(h): pair for h, pair in r.items()} for r in trial["stops"]
                ]}
                row["plain"] = blank["words"]
                if seed == 1501:
                    row["joint"] = capture(lib, clear, blank, [(312, 564), (312, 724)])
            if not held:
                row["pair"] = capture(lib, clear, blank, [(312, 724)], paired=1)["312/724"]
            # Keep both the original cut and a separately funded continuation.
            target = [(312, 724)]
            row["five"] = capture(lib, clear, blank, target, paired=2)["312/724"]
            if seed == 1500 or held:
                row["extension"] = capture(lib, clear, blank, target, paired=2, extra=4)
            split = bank
            for u in reversed(meter.grants(m, raw["sourcePairs"], "location")):
                split = meter.settle(split, [u])
            row["changed"] = meter.paid_words(bank, clear) != meter.paid_words(bank, split)
            assert capture(lib, split, blank, target, paired=2)["312/724"] == row["five"]
            if "extension" in row:
                assert capture(lib, split, blank, target, paired=2, extra=4) == row["extension"]
        print(seed, "all sixteen placements", flush=True)
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    cli.add_argument("--held", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    raw = json.dumps(run(args.held), sort_keys=True, separators=(",", ":")).encode()
    file = HERE / ("held.json.xz" if args.held else "trains.json.xz")
    if args.record:
        file.write_bytes(lzma.compress(raw, preset=5))
    assert lzma.decompress(file.read_bytes()) == raw
