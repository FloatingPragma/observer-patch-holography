"""Acquire each signed book twice using opposite native service traversals."""

from dataclasses import replace
from gzip import compress, decompress
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402

SITES = {
    2: [38, 37, 35, 33, 56, 100, 0, 7, 96, 129, 64, 134, 4, 29, 18, 23],
    202: [12, 25, 27, 5, 44, 46, 0, 3, 14, 29, 16, 48, 8, 19, 6, 1],
}


def setup(level, priority, kind, extension=None, seed=1477):
    p = prepare(level, seed=seed, reverse_priority=priority)
    ids = SITES[level][: dict(long=16, short=15, work=12)[kind]]
    if extension is not None:
        assert kind == "long" and 1 <= len(extension) <= 4
        ids = ids[:12] + extension
    assert p.active[ids].all()
    # Trim only an idle suffix. Preserve both lanes and all register labels.
    sink = (max(*ids, int(p.bea)) // 2 + 1) * 2
    near = np.full((sink + 1, 3), sink, dtype=np.int32)
    incoming = np.full_like(near, -1)
    active = np.zeros(sink + 1, dtype=bool)
    active[ids] = True
    for u in ids:
        near[u] = [v if v in ids else sink for v in p.near[u]]
        peers = [int(v) for v in p.priority[u] if v in ids]
        incoming[u, : len(peers)] = peers
    stock = active.astype(np.int32)
    if kind == "work":
        stock *= 2
    else:
        stock[ids[-1]] += 900000 if kind == "long" else 60000
    a = replace(
        p,
        names=p.names[: sink // 2],
        sink=sink,
        near=near,
        priority=incoming,
        active=active,
        hand=p.hand[: sink + 1].copy(),
        stock=stock,
        sources=ids if kind == "work" else ids[-1:],
        mask=np.zeros_like(stock, dtype=np.uint8),
    )
    return a, ids


def measure(a, ids, kind, reverse):
    bank = Settlement(a).advance(reverse=reverse)
    assert bank.settled and all(bank.stock[u] == 1 for u in ids)
    words = [bank.words(u).tobytes().hex() for u in ids]
    result = dict(words=words)
    if kind == "work":
        work = {}
        for i, m in [(0, 865), (0, 864), (3, 6055), (3, 6054)] + [
            (j, 12110) for j in (0, 1, 2, 3, 6, 8)
        ]:
            child = reserve(bank, {ids[i]: m})
            advance_reserved(child, {ids[i]: m}, reverse=reverse)
            assert child.settled and not child.remaining
            assert child.stock[a.sink] == len(ids) + m
            batch = []
            for u, old in zip(ids, words, strict=True):
                w = child.words(u).tobytes().hex()
                assert w.startswith(old) and child.stock[u] == 1
                batch.append(w[len(old) :])
            work[f"{i}-{m}"] = batch
        result["purchases"] = work
    return result


def collect(extensions=None, phases=False, budgets=None):
    records = []
    for n in SITES:
        for priority in (False, True):
            kinds = ("work", "short", "long") if extensions is None else ("long",)
            trials = [(k, None) for k in kinds]
            if phases:
                trials = [("long", j) for j in range(14)]
            if budgets:
                assert not phases
                trials = [("long", depth) for depth in range(1, len(budgets) + 1)]
            for kind, j in trials:
                extra = None if extensions is None else extensions[n]
                if budgets:
                    extra = extra[:j]
                a, ids = setup(n, priority, kind, extra)
                if budgets:
                    a.stock[ids[-1]] = 1 + budgets[j - 1]
                elif j is not None:
                    a.stock[ids[-1]] = 100001
                    a.stock[ids[7]] += j
                    a.sources = [ids[7], ids[-1]] if j else ids[-1:]
                row = measure(a, ids, kind, False)
                assert row == measure(a, ids, kind, True)
                if budgets:
                    row["depth"] = j
                elif j is not None:
                    row["phase"] = j
                row.update(
                    kind=kind,
                    level=n,
                    priority=priority,
                    sites=ids,
                    addresses=[a.address(v) for v in ids],
                    sink=a.sink,
                    doors=a.near[ids].tolist(),
                    incoming=a.priority[ids].tolist(),
                    first=a.hand[ids].tolist(),
                    stock=a.stock[ids].tolist(),
                )
                records.append(row)
                print(
                    n,
                    priority,
                    kind,
                    sum(len(w) // 2 for w in row["words"]),
                    flush=True,
                )
    return json.dumps(records, sort_keys=True, separators=(",", ":")).encode()


def main(filename="books.json.gz", extensions=None, phases=False, budgets=None):
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")
    raw = collect(extensions, phases, budgets)
    path = HERE / filename
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, compresslevel=5, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print("Native books match.")


if __name__ == "__main__":
    main()
