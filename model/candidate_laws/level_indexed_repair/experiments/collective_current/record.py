"""Acquire cleared reference, concurrent release and serial single-release controls."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "four_body_field"))
from books import prepare_witness, read_trials, settle, working_books


def words(books):
    return {u: b["words"] for u, b in books.items() if b["words"]}


def record(seed):
    original = {
        tuple(a["plan"]): a["books"] for a in read_trials() if a["seed"] == seed
    }
    opening, witness = prepare_witness(seed)
    prefix = working_books(opening, opening)
    for b in prefix.values():
        del b["words"]
    references = []
    # The full donor scan comes first. The last two comparisons put the
    # counterfactual current on the already charted four-unit histories.
    for base, additions in [([0, 1, 8], range(38)), ([0, 0, 1], [8]), ([0, 1, 1], [8])]:
        reference = settle(opening, base)
        scans = []
        for source in additions:
            serial = settle(reference, [source])
            joint = settle(opening, base + [source])
            current = working_books(opening, joint)
            if tuple(sorted(base + [source])) in original:
                assert current == original[tuple(sorted(base + [source]))]
            scans.append(
                dict(
                    source=source,
                    serial=words(working_books(reference, serial)),
                    joint=words(current),
                )
            )
        references.append(
            dict(
                base=base,
                reference=words(working_books(opening, reference)),
                scans=scans,
            )
        )
    return dict(
        seed=seed,
        openingCredit=witness["afterProbeCredit"],
        sink=int(opening.a.sink),
        opening=prefix,
        references=references,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    result = [record(s) for s in (1879, 1901)]
    path = HERE / "books.json.gz"
    raw = json.dumps(result, separators=(",", ":")).encode()
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        len(result),
        "whole spheres,",
        sum(len(b["scans"]) for r in result for b in r["references"]),
        "matched comparisons",
    )
