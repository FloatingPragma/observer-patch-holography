"""Collect the final free walk on complete spheres using the unchanged native service."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parents[1] / "work/acquire.py"))
PRIOR = HERE.parents[3] / "joint/pair_line/return_scan/natural/books.json.gz"


def take(level, seed=1477):
    op = BASE["prepare"](level, seed=seed)
    bank = BASE["Settlement"](op)
    goal = int(op.stock.sum() - op.active.sum())
    # At most one payment per physical drain-facing door per eligible visit.
    max_drains = int(np.count_nonzero((op.near == op.sink) & op.active[:, None]))
    tail = []
    initial = None
    while not bank.settled:
        remaining = goal - int(bank.stock[-1])
        if remaining > 1:
            bank.advance(limit=max(1, (remaining - 2) // max_drains))
            continue
        if remaining == 0:
            bank.advance()
            break
        sole = np.flatnonzero(bank.stock[:-1] > 1)
        assert (
            len(sole) == 1
            and bank.stock[sole[0]] == 2
            and np.all(bank.stock[:-1][op.active[:-1]] >= 1)
        )
        u = int(sole[0])
        if initial is None:
            initial = int(bank.progress[0])
        k = int(bank.hand[u])
        v = int(bank.near[u, k])
        before = int(bank.debit[u])
        bank.advance(limit=1)
        if int(bank.debit[u]) == before:
            continue

        def name(i):
            return str(2 * int(op.names[i // 2]) + i % 2)

        sent = int(bank.words(u)[-1])
        assert sent & 7 == k
        if v != op.sink:
            r = int(bank.words(v)[-1])
            assert (
                3 <= r & 7 < 6
                and int(op.priority[v, (r & 7) - 3]) == u
                and sent >> 3 == r >> 3
            )
        tail.append(
            [
                name(u),
                None if v == op.sink else name(v),
                sent,
                None if v == op.sink else int(bank.words(v)[-1]),
                int(bank.debit[u]),
                None if v == op.sink else int(bank.credit[v]),
            ]
        )
    assert bank.stock[-1] == goal and bank.debit.sum() - bank.credit.sum() == goal
    return dict(
        lastWalk=tail,
        issues=int(bank.debit.sum()),
        workingReceipts=int(bank.credit.sum()),
        firstCut=initial,
        services=int(bank.progress[0]),
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    older = json.loads(gzip.decompress(PRIOR.read_bytes()))
    data = {}
    for level in (0, 1, 2, 3, 4, 5, 202):
        row = take(level)
        if str(level) in older:
            assert all(
                row[k] == older[str(level)][k]
                for k in ("lastWalk", "issues", "workingReceipts")
            )
        else:
            data[level] = row
        print(
            level,
            row["issues"],
            "issues,",
            len(row["lastWalk"]),
            "last transfers",
            flush=True,
        )
    ensemble = {seed: take(202, seed) for seed in range(1478, 1493)}
    extra = json.dumps(ensemble, sort_keys=True, separators=(",", ":")).encode()
    extra_file = HERE / "seeds202.json.gz"
    if sys.argv[1:] and not extra_file.exists():
        with extra_file.open("xb") as stream:
            stream.write(gzip.compress(extra, mtime=0))
    assert gzip.decompress(extra_file.read_bytes()) == extra
    print("Fifteen held standard 202 settlements reproduced.", flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "natural.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
