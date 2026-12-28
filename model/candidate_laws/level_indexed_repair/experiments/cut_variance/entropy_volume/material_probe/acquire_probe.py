"""Acquire paid words for simultaneous post-clearance grants on two openings."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
sys.path.insert(0, str(BASE))
from acquire import Settlement, grants, paid_words, prepare, settle  # noqa: E402

MASKS = (2, 3, 6, 7, 10, 11, 14, 15)


def acquire(seed, paired):
    parent = BASE if seed == 1500 else BASE / "nested_sources"
    path = parent / f"books-202-{seed}.json.gz"
    original = json.loads(gzip.decompress(path.read_bytes()))
    bank = Settlement(prepare(202, seed=seed, stock=4, reverse_priority=True)).advance()
    trials = {}
    for m in MASKS:
        clear = settle(bank, grants(m, original["sourcePairs"], "location"))
        assert (
            paid_words(bank, clear)
            == original["modes"]["location"]["runs"][str(m)]["words"]
        )
        trials[m] = {}
        if paired:
            trial = settle(clear, [26] * 11 + [144] * 10)
            trials[m]["11+10"] = paid_words(clear, trial)
        else:
            for k in range(1, 9) if seed == 1500 else [5]:
                trial = settle(clear, [26] * k)
                trials[m][k] = paid_words(clear, trial)
    print("Completed native opening", seed, flush=True)
    return trials


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--paired", action="store_true", help="run the two-site probe")
    opt = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions")
    for seed in (1500, 1501):
        raw = json.dumps(
            acquire(seed, opt.paired), sort_keys=True, separators=(",", ":")
        ).encode()
        name = "paired" if opt.paired else "probes"
        path = HERE / f"{name}-{seed}.json.gz"
        if opt.record:
            path.write_bytes(gzip.compress(raw, mtime=0))
        else:
            assert gzip.decompress(path.read_bytes()) == raw
