"""Move one paid exit across the incident receipt. Read the order remotely."""

import argparse
from dataclasses import replace
import gzip
from itertools import combinations, product
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
c = runpy.run_path(str(HERE.parent / "acquire.py"))
U, F, W, A, B, P, L, J, R, K = (c[k] for k in ("U", "F", "W", "A", "B", "P", "L", "J", "R", "K"))
V = 32676988
READERS = (F, U, W, P, A, B, J, K, L, R, V)


def originals(bank):
    """Expand retained copies using physical register names at either width."""
    def name(k):
        return 2 * int(bank.a.names[k // 2]) + int(k % 2)

    pairs = tuple(combinations(range(5), 2))
    pages = {}
    for i, index in zip(*np.nonzero(bank.page), strict=True):
        stamp, author = divmod(int(bank.page[i, index]), 1 << 32)
        x, y = pairs[index]
        pages.setdefault(str(name(i)), []).append(
            [(1 << x) + (1 << y), name(author - 1), stamp]
        )
    return pages


def experiment(bare, ids, left, right, apparatus, early, reverse, labels=None):
    sides = {F: U, U: F, W: A, P: B, A: left, B: right, J: K}
    for v in c["sphere"].chart(F):
        if v != U:
            doors = c["sphere"].chart(v)
            sides[v] = doors[(doors.index(F) + 1) % 3]
    grants = [F] * 9 + list(c["PARK"][:4])
    prefix = [F] * 9 + [U]
    if apparatus != "original":
        sides[V] = F
        grants[8] = V
        prefix = [F] * 8 + [U, F, V]
    cold = c["opening"](bare, ids, [F, W, P, A, B], sides)
    if apparatus == "marked" or labels is not None:
        masks = np.zeros_like(cold.a.mask)
        for h, mask in zip((V, W, A), labels or (1, 0, 0), strict=True):
            masks[ids[h]] = mask
        cold = c["sphere"].Settlement(replace(cold.a, mask=masks)).advance()
        assert cold.settled and not c["lab"]["counts"](cold).any()
    bank = c["funded"](cold, ids, grants)
    start = c["lab"]["counts"](bank)
    c["issues"](bank, ids, prefix + ([U] if early else []) + [F])
    bank.advance(reverse=reverse)
    assert bank.settled and not bank.credit[0] and not bank.credit[bank.a.bea]
    words = c["lab"]["delta"](bank, start)
    if labels is not None:
        return dict(words=words, pages=originals(bank))
    # Each assay uses a separate continuation from the same settled bank.
    probes = c["prices"](bank, ids, READERS)
    return dict(words=words, probes=probes, grants=grants)


def apparatus(width, priority):
    enrolled = set(READERS) | set(c["PARK"])
    for u in (F, V):
        for v in c["sphere"].chart(u):
            enrolled.add(v)
            enrolled.update(c["sphere"].chart(v))
    return c["lab"]["apparatus"](width, priority, False, enrolled)


def acquire(width):
    out = []
    for priority in range(2):
        bare, ids, roster = apparatus(width, priority)
        runs = {}
        for a, b, mode, early in product((J, L), (J, R), ("original", "plain", "marked"), (0, 1)):
            settings = (bare, ids, a, b, mode, early)
            row = experiment(*settings, False)
            assert experiment(*settings, True) == row
            runs[f"{a}/{b}/{mode}/{early}"] = row
        out.append(dict(priority=priority, roster=roster, runs=runs))
    return out


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    records = acquire(5)
    assert records == acquire(9)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "order.json.gz"
    if args.record:
        with file.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Both orders on the original, rerouted and marked inlets reproduced.")
