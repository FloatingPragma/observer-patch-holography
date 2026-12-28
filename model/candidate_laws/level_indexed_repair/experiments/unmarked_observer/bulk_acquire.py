"""Acquire one bulk release and the two held four-unit exposures from its cleared bank."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "three_source"
sys.path.insert(0, str(PREVIOUS))
from acquire import cold_bank, paying_sides, read_exposure, readers, settle
from check import calibrate, load
from held import PLANS, MASK


def forecast(position, plan, rules):
    counts = [0] * 6
    for source in plan:
        outlet, position = rules[position][MASK[source]]
        counts[outlet] += 1
    return counts


def acquire(seed, dose):
    cold = cold_bank(seed)
    assert cold.a.bea == 11 and sorted(cold.near[0].tolist()) == [3, 5, 11]
    outlets, sides = readers(cold)
    rows = load(seed)["entries"]
    rules = calibrate(rows)
    samples = []
    for i, j, before, _, _, _ in rows:
        base = settle(cold, {0: i, 1: j})
        assert paying_sides(base) == before
        batch = settle(base, {0: dose})
        after = before
        for _ in range(16):
            after = rules[after][1][1]
        periodic = after
        for _ in range(162):
            periodic = rules[periodic][1][1]
        assert periodic == after and paying_sides(batch) == after
        books = {
            u: batch.words(u)[base.credit[u] + base.debit[u] :].tobytes().hex()
            for u in (0, 3, 5, 11)
        }
        graduated, _ = read_exposure(base, batch, outlets, sides)
        assert sum(graduated) == dose
        forecasts = [forecast(after, plan, rules) for plan in PLANS]
        counts = []
        for plan, expected in zip(PLANS, forecasts):
            actual, _ = read_exposure(batch, settle(batch, plan), outlets, sides)
            assert expected == actual and sum(actual) == 4
            counts.append(actual)
        samples.append(
            dict(preparation=[i, j], local=books, bulkCounts=graduated, held=counts)
        )
    return samples


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--seed", type=int, choices=(1879, 1901), required=True)
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--dose", type=int, choices=(16, 178), default=16)
    args = cli.parse_args()
    data = acquire(args.seed, args.dose)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / f"bulk-{args.dose}-{args.seed}.json.gz"
    if args.write:
        target.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(target.read_bytes()) == raw
    print(args.seed, len(data), len(raw), flush=True)
