"""Collect every local unmarked paid opcode from one simultaneous sixteen-unit dose."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SCIENCE = HERE.parent / "three_source"
sys.path.insert(0, str(SCIENCE))
from acquire import cold_bank, paying_sides, settle, readers, read_exposure
from check import load
from held import PLANS


def run(seed):
    cold = cold_bank(seed)
    sites = list(range(38))
    assert list(cold.a.active.nonzero()[0]) == sites
    enrolled = load(seed)["entries"]
    successors = {r[2]: r[3] for r in enrolled}
    samples = []
    for i, j, before, *_ in enrolled:
        prep = settle(cold, {0: i, 1: j})
        assert paying_sides(prep) == before
        batch = settle(prep, {0: 16})
        after = before
        for _ in range(16):
            after = successors[after]
        assert paying_sides(batch) == after
        words = [
            (batch.words(u)[prep.credit[u] + prep.debit[u] :] & 7).tobytes().hex()
            for u in sites
        ]
        counts = [
            read_exposure(batch, settle(batch, plan), *readers(batch))[0]
            for plan in PLANS
        ]
        if (seed, i, j) == (1879, 3, 0):
            for u, cap, initial_credit, initial_entry, final_credit, final_entry in (
                (3, 49, 102, 207, 127, 256),
                (8, 33, 94, 191, 111, 224),
            ):
                assert int(prep.credit[u]) == initial_credit
                assert int(prep.credit[u] + prep.debit[u]) == initial_entry
                word = bytes.fromhex(words[u])
                assert len(word) > cap
                assert initial_entry + cap == final_entry
                assert (
                    initial_credit + sum(op >= 3 for op in word[:cap]) == final_credit
                )
            assert counts == [[0, 1, 1, 1, 1, 0], [1, 1, 0, 1, 1, 0]]
        samples.append([i, j, after, words, counts])
    return samples


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("seed", type=int, choices=[1879, 1901])
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    samples = run(args.seed)
    data = json.dumps(samples, separators=(",", ":")).encode()
    target = HERE / f"reporters-{args.seed}.json.gz"
    if args.write:
        target.write_bytes(gzip.compress(data, mtime=0))
    assert data == gzip.decompress(target.read_bytes())
    print(args.seed, len(samples), len(data))
