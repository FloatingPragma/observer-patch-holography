"""Native Level 2 probe flights with one quiet, delayed, or radiating central unit."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[3])]
from continuation import advance_reserved as admit, reserve  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402
from read import CENTER, CATCH, ranges  # noqa: E402


def mark(bank):
    return bank.debit + bank.credit


def words(bank, old):
    return {
        str(u): bank.words(int(u))[old[u] :].tobytes().hex()
        for u in np.flatnonzero(mark(bank) > old)
    }


def flight(bank, src):
    cut = mark(bank)
    admit(bank, [src])
    assert bank.settled
    return words(bank, cut)


def job(bank, u):
    child = reserve(bank, [u, u])
    cut = mark(child)
    for cost in range(1, 3):
        admit(child, [u], limit=0)
        while not child.settled and mark(child)[u] == cut[u]:
            child.advance(limit=1)
        if mark(child)[u] != cut[u]:
            return [cost, words(child, cut)]
    raise AssertionError("Unpaid task")


def acquire():
    output = {"seeds": {}}
    for seed in range(1477, 1481):
        op = prepare(2, stock=1, seed=seed)
        a = op.stock.copy()
        a[[CENTER, CATCH]] = 0
        cold = Settlement(replace(op, stock=a, mask=np.zeros_like(op.mask))).advance()
        graph = {
            int(u): [list(map(int, op.near[u])), list(map(int, op.priority[u]))]
            for u in np.flatnonzero(op.active[: op.sink])
        }
        assert graph == output.setdefault("chart", graph)
        assert op.sink == output.setdefault("sink", op.sink)
        radii = ranges(graph, CENTER)
        seeds = sorted(u for u, r in radii.items() if 2 <= r <= 4 and u != CATCH)
        prep = {}
        rows = {}
        for arm, dose in [("dark", 0), ("early", 1), ("late", 0), ("pulse", 2)]:
            warm = reserve(cold, {CENTER: dose})
            cut = mark(warm)
            admit(warm, [CENTER] * dose)
            prep[arm] = dict(
                credits=words(warm, cut),
                center=job(warm, CENTER),
                catcher=job(warm, CATCH),
            )
            for src in seeds:
                b = reserve(warm, [src, CENTER])
                first = flight(b, src)
                rest = {}
                if arm == "late" and str(CENTER) in first:
                    assert int(b.credit[CENTER]) == 1 and b.debit[CENTER] == 0
                    rest = flight(b, CENTER)
                rows.setdefault(src, {})[arm] = {
                    "first": first,
                    "rest": rest,
                    "catcher": job(b, CATCH),
                }
        output["seeds"][seed] = {"prep": prep, "rows": rows}
    return output


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions; --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("All central admissions, probe flights and separate job bids reproduce.")
