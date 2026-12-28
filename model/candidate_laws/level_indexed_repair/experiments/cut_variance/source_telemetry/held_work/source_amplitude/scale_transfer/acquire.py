"""Continue the registered cold openings with every absent/near/far grant combination."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[3]
sys.path.insert(0, str(CUT.parent))
from cut_variance.acquire import Settlement, paid_words, prepare, settle, switches


def acquire():
    result = {}
    for seed in (1499, 1500, 1501):
        source = (
            CUT
            / ("nested_sources" if seed == 1501 else "")
            / f"books-202-{seed}.json.gz"
        )
        original = json.loads(gzip.decompress(source.read_bytes()))
        bank = Settlement(
            prepare(202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        pairs = switches(bank)
        assert [list(pair) for pair in pairs] == original["sourcePairs"]
        rows = {}
        for pattern in product(range(3), repeat=4):
            grants = [
                pair[digit - 1]
                for pair, digit in zip(pairs, pattern, strict=True)
                if digit
            ]
            run = settle(bank, grants)
            words = paid_words(bank, run)
            if 2 not in pattern:
                mask = sum(1 << i for i, digit in enumerate(pattern) if digit)
                assert words == original["modes"]["present"]["runs"][str(mask)]["words"]
            if 0 not in pattern:
                mask = sum(1 << i for i, digit in enumerate(pattern) if digit == 2)
                assert (
                    words == original["modes"]["location"]["runs"][str(mask)]["words"]
                )
            rows["".join(map(str, pattern))] = words
        result[str(seed)] = rows
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    archive = HERE / "books.json.gz"
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    if args.record:
        archive.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(archive.read_bytes())
    print("All 243 native clearings and original menu overlaps verified.")
