"""Settle each funding placement and buy a single query at the central observer."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[1]
sys.path[:0] = [str(CUT), str(CUT / "entropy_volume/material_probe")]
from acquire import Settlement, grants, paid_words, prepare, settle  # noqa: E402
from read_probe import load  # noqa: E402

MASKS = (0, 4, 8, 12)
DOSES = (1, 2, 4, 8, 16, 32)


def source_data(seed):
    folder = CUT / "nested_sources" if seed == 1501 else CUT
    return load(folder / f"books-202-{seed}.json.gz")


def measure(seed):
    data = source_data(seed)
    bank = Settlement(prepare(202, seed=seed, stock=4, reverse_priority=True)).advance()
    out = {}
    for mask in MASKS:
        source = settle(bank, grants(mask, data["sourcePairs"], "location"))
        assert (
            paid_words(bank, source)
            == data["modes"]["location"]["runs"][str(mask)]["words"]
        )
        queries = {}
        for dose in DOSES:
            words = paid_words(source, settle(source, [0] * dose))
            queries[str(dose)] = words
        out[str(mask)] = queries
    print(f"Enrolled native queries complete for {seed}", flush=True)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification needs assertions")
    out = {str(seed): measure(seed) for seed in (1501, 1499, 1500)}
    raw = json.dumps(out, separators=(",", ":"), sort_keys=True).encode()
    target = HERE / "questions.json.gz"
    if args.record:
        target.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert raw == gzip.decompress(target.read_bytes())


if __name__ == "__main__":
    main()
