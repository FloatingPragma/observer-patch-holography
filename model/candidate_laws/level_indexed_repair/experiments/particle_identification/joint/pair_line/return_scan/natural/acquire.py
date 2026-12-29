"""Census for the two-return motif in unmodified standard settlements."""

from collections import deque
from dataclasses import dataclass
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[5]
sys.path.insert(0, str(LAW))
from opening import prepare  # noqa: E402
from engine import Settlement  # noqa: E402


@dataclass
class Cut:
    stock: np.ndarray
    hand: np.ndarray
    credit: np.ndarray
    debit: np.ndarray

    @classmethod
    def read(cls, bank):
        return cls(
            *(getattr(bank, k).copy() for k in ("stock", "hand", "credit", "debit"))
        )


def central(bank):
    count = 0
    example = None
    for j in np.flatnonzero(bank.a.active).tolist():
        words = bank.words(j)
        op = words & 7
        if len(op) < 4:
            continue
        starts = np.flatnonzero(
            (op[:-3] < 3) & (op[1:-2] >= 3) & (op[2:-1] < 3) & (op[3:] >= 3)
        )
        if not len(starts):
            continue
        u = bank.near[j, op[starts]]
        v = bank.near[j, op[starts + 2]]
        good = starts[
            (u != v)
            & (u == bank.priority[j, op[starts + 1] - 3])
            & (v == bank.priority[j, op[starts + 3] - 3])
        ]
        count += len(good)
        if example is None and len(good):
            t = int(good[0])
            example = dict(
                station=bank.a.address(j),
                prefix=words[:t].tobytes().hex(),
                four=words[t : t + 4].tobytes().hex(),
                neighbours=[
                    None if k == bank.a.sink else bank.a.address(k)
                    for k in bank.near[j]
                ],
                incoming=[
                    None if k < 0 else bank.a.address(k) for k in bank.priority[j]
                ],
            )
    return count, example


def sample(bank, j, a, b, cs):
    o = bank.a
    core = {j, a, b}
    rim = {int(v) for i in core for v in o.near[i] if v != o.sink} - core

    def key(u):
        return str(2 * int(o.names[u // 2]) + u % 2)

    pages = {}
    for u in sorted(core | rim):
        words = bank.words(u)
        indices = [int(s.credit[u] + s.debit[u]) for s in cs]
        pages[key(u)] = {
            "prior": words[: indices[0]].tobytes().hex(),
            "four": [words[k:e].tobytes().hex() for k, e in zip(indices, indices[1:])],
            "neighbours": [None if v == o.sink else key(int(v)) for v in o.near[u]],
            "incoming": [None if v < 0 else key(int(v)) for v in o.priority[u]],
        }
    return {
        "path": [key(u) for u in (j, a, j, b, j)],
        "pages": pages,
        "domainSurplus": int(np.maximum(cs[0].stock[:-1] - 1, 0).sum()),
        "issuedThroughReturn": int(cs[-1].debit.sum()),
    }


def one(level):
    op = prepare(level)
    bank = Settlement(op)
    cuts = deque([Cut.read(bank)], maxlen=5)
    counts = dict(local=0, quietRim=0, globalOne=0)
    witnesses = {}
    tags = {k: set() for k in counts}
    joins = {k: set() for k in counts}
    full_surplus = 3 * int(op.active.sum())
    last_walk = []

    def physical(u):
        return str(2 * int(op.names[u // 2]) + int(u % 2))

    while not bank.settled:
        prev = cuts[-1]
        bank.advance(limit=1)
        cuts.append(Cut.read(bank))
        if full_surplus - int(prev.stock[-1]) == 1:
            payers = np.flatnonzero(bank.debit != prev.debit)
            assert len(payers) <= 1
            if len(payers):
                u = int(payers[0])
                sent = int(bank.words(u)[-1])
                v = int(op.near[u, sent & 7])
                assert prev.stock[u] == 2 and bank.debit[u] == prev.debit[u] + 1
                if v == op.sink:
                    ticket = [physical(u), None, sent, None, int(bank.debit[u]), None]
                else:
                    assert prev.stock[v] == 1 and bank.credit[v] == prev.credit[v] + 1
                    ticket = [
                        physical(u),
                        physical(v),
                        sent,
                        int(bank.words(v)[-1]),
                        int(bank.debit[u]),
                        int(bank.credit[v]),
                    ]
                last_walk.append(ticket)
        if len(cuts) < 5:
            continue
        c, f, g, h, k = cuts
        # Starting stock identifies the unique available local unit. Its two
        # natural departures must be followed by the matching opposite issue.
        jj = np.flatnonzero(
            (c.stock[:-1] == 2)
            & (f.debit[:-1] == c.debit[:-1] + 1)
            & (k.debit[:-1] == c.debit[:-1] + 2)
            & (k.credit[:-1] == c.credit[:-1] + 2)
        )
        if not len(jj):
            continue
        aa = op.near[jj, c.hand[jj]]
        bb = op.near[jj, (c.hand[jj] + 1) % 3]

        def end_turns(v):
            return (
                (v != op.sink)
                & (c.stock[v] == 1)
                & (k.debit[v] == c.debit[v] + 1)
                & (k.credit[v] == c.credit[v] + 1)
                & (op.near[v, c.hand[v]] == jj)
            )

        ok = (
            (aa != bb)
            & end_turns(aa)
            & end_turns(bb)
            & (g.debit[aa] == f.debit[aa] + 1)
            & (h.debit[jj] == g.debit[jj] + 1)
            & (k.debit[bb] == h.debit[bb] + 1)
        )
        for j, a, b in zip(jj[ok].tolist(), aa[ok].tolist(), bb[ok].tolist()):
            core = {j, a, b}
            rim = {int(v) for u in core for v in op.near[u] if v != op.sink} - core
            quiet = all(
                c.credit[u] == k.credit[u] and c.debit[u] == k.debit[u] for u in rim
            )
            global_one = int(c.stock[-1]) + int(op.active.sum()) + 1 == int(
                op.stock.sum()
            )
            assert not global_one or quiet
            labels = tuple(
                int(bank.words(u)[int(s.credit[u] + s.debit[u]) - 1]) >> 3
                for u, s in ((j, f), (a, g), (j, h), (b, k))
            )
            if not any(labels) and "unmarked" not in witnesses:
                witnesses["unmarked"] = sample(bank, j, a, b, cuts)
            for name, present in (
                ("local", True),
                ("quietRim", quiet),
                ("globalOne", global_one),
            ):
                if present:
                    counts[name] += 1
                    tags[name].add(labels)
                    joins[name].add(j)
                    if name not in witnesses:
                        witnesses[name] = sample(bank, j, a, b, cuts)
    bare, first = central(bank)
    return {
        "lastWalk": last_walk,
        "working": int(op.active.sum()),
        "homes": len(op.names),
        "issues": int(bank.debit.sum()),
        "workingReceipts": int(bank.credit.sum()),
        "sources": [op.address(u) for u in op.sources],
        "bare": bare,
        "bareExample": first,
        "counts": counts,
        "distinctCentres": {k: len(v) for k, v in joins.items()},
        "payloads": {k: sorted(v) for k, v in tags.items()},
        "witnesses": witnesses,
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {}
    for level in (0, 1, 2, 3, 202):
        row = one(level)
        data[str(level)] = row
        print(level, row["bare"], row["counts"], flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
