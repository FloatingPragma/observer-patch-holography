"""Collect the native outlet books for all three-source settings on two complete orbits."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
sys.path.insert(0, str(LAW))
from engine import Settlement, prepare
from continuation import advance_reserved, reserve

SOURCES = (0, 1, 8)
SEEDS = (1879, 1901)


def encode(value):
    return json.dumps(value, separators=(",", ":"), sort_keys=True).encode()


def cold_bank(seed):
    return Settlement(prepare(level=0, seed=seed, placement=1, stock=4)).advance()


def settle(start, grants):
    if not grants:
        return start
    child = reserve(start, grants)
    advance_reserved(child, grants)
    assert child.settled and np.all(child.stock[child.a.active] == 1)
    return child


def paying_sides(bank):
    # Every working hand was paid on the cold run. The last local debit and
    # the registered cyclic order determine the next side independently.
    sites = np.flatnonzero(bank.a.active)
    return bytes(bank.hand[sites].astype(np.uint8)).hex()


def compare_sides(start, run, before):
    # Re-establish all next sides from actual counts on this bounded exposure.
    assert np.array_equal(
        run.hand[: len(before)],
        (before + run.debit[: len(before)] - start.debit[: len(before)]) % 3,
    )


def readers(bank):
    outlets = np.flatnonzero(bank.a.active & (bank.near == bank.a.sink).any(axis=1))
    assert list(outlets) == list(range(32, 38))
    sides = [bank.near[u].tolist().index(bank.a.sink) for u in outlets]
    return outlets, sides


def read_exposure(start, run, outlets, sides, keep=False):
    counts = []
    traces = []
    for u, side in zip(outlets, sides):
        begin = int(start.credit[u] + start.debit[u])
        words = run.words(u)[begin:]
        ops = words & 7
        count = int(np.count_nonzero(ops == side))
        assert count == run.sent[u, side] - start.sent[u, side]
        assert np.count_nonzero(ops >= 3) == run.credit[u] - start.credit[u]
        counts.append(count)
        if keep:
            traces.append(
                dict(
                    site=int(u),
                    collectorSide=side,
                    words=words.tobytes().hex(),
                    entry=begin,
                    credit=int(start.credit[u]),
                    previousIssues=int(start.sent[u, side]),
                )
            )
    return counts, traces


def census(seed):
    cold = cold_bank(seed)
    sites = np.flatnonzero(cold.a.active)
    assert np.array_equal(sites, np.arange(38))
    first = cold.hand[sites].copy()
    for u in sites:
        ops = cold.words(u) & 7
        paid = ops[ops < 3]
        assert paid.size > 0 and (int(paid[-1]) + 1) % 3 == int(cold.hand[u])
    outlets, sides = readers(cold)
    entries = []
    for j in range(6):
        for i in range(162):
            prep = {u: n for u, n in ((0, i), (1, j)) if n}
            start = settle(cold, prep)
            compare_sides(cold, start, first)
            baseline = start.hand[sites].copy()
            exposure = []
            successor = {}
            for mask in range(8):
                grants = [u for bit, u in enumerate(SOURCES) if mask & (1 << bit)]
                run = settle(start, grants)
                counts, _ = read_exposure(start, run, outlets, sides)
                assert sum(counts) == len(grants)
                exposure.append(counts)
                if mask in (1, 2):
                    compare_sides(start, run, baseline)
                    successor[str(mask)] = paying_sides(run)
            entries.append(
                [i, j, paying_sides(start), successor["1"], successor["2"], exposure]
            )
    profiles = {r[2] for r in entries}
    assert len(profiles) == len(entries) == 972
    assert {r[3] for r in entries} == {r[4] for r in entries} == profiles
    return dict(seed=seed, cold=cold.fingerprint(), entries=entries)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    ap.add_argument("--seed", type=int, choices=SEEDS, required=True)
    args = ap.parse_args()
    data = census(args.seed)
    raw = encode(data)
    path = HERE / f"census-{args.seed}.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw
    print(args.seed, len(data["entries"]), sha256(raw).hexdigest())
