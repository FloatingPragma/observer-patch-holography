"""Acquire independent serial probes, then measure the predicted turn columns."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
N = BASE["N"]
WATCH = BASE["WATCH"]
P = run_path(str(HERE / "protocol.py"))


def opening(payer, priority, depth):
    # Retain the induced contacts of the same bounded placement.
    ids = N["SITES"][202] + [8, payer] + [35, 56, 83][:depth]
    p = N["prepare"](202, seed=1477, reverse_priority=priority)
    assert p.active[ids].all()
    sink = (max(*ids, int(p.bea)) // 2 + 1) * 2
    near = np.full((sink + 1, 3), sink, dtype=np.int32)
    incoming = np.full_like(near, -1)
    active = np.zeros(sink + 1, dtype=bool)
    active[ids] = True
    for u in ids:
        near[u] = [v if v in ids else sink for v in p.near[u]]
        peers = [v for v in p.priority[u] if v in ids]
        incoming[u, : len(peers)] = peers
    stock = active.astype(np.int32)
    stock[payer] += 300
    a = replace(
        p,
        names=p.names[: sink // 2],
        sink=sink,
        near=near,
        priority=incoming,
        active=active,
        hand=p.hand[: sink + 1].copy(),
        stock=stock,
        sources=[payer],
        mask=np.zeros_like(stock, dtype=np.uint8),
    )
    return ids, a


def tails(parent, ids, buyer, units, reverse, serial=False):
    child = N["reserve"](parent, {buyer: units})
    prefix = [parent.words(u).tobytes() for u in ids]
    cuts = [len(w) for w in prefix]
    cases = []
    for m in range(1, units + 1) if serial else (units,):
        N["advance_reserved"](child, {buyer: 1 if serial else units}, reverse=reverse)
        assert child.settled and child.stock[parent.a.sink] == 300 + m
        assert all(child.stock[u] == 1 for u in ids)
        batch = []
        for j, u in enumerate(ids):
            words = child.words(u)
            batch.append(words[cuts[j] :].tobytes().hex())
            cuts[j] = len(words)
        cases.append(batch)
    assert not child.remaining
    assert all(
        child.words(u).tobytes().startswith(w) for u, w in zip(ids, prefix, strict=True)
    )
    return cases if serial else cases[0]


def run(ids, a, reverse):
    bank = N["Settlement"](a).advance(reverse=reverse)
    assert bank.settled and bank.stock[a.sink] == 300
    out = dict(
        sites=ids,
        doors=a.near[ids].tolist(),
        incoming=a.priority[ids].tolist(),
        first=a.hand[ids].tolist(),
        sink=a.sink,
        journals=[list(bank.journal(u)) for u in WATCH],
        words=[bank.words(u).tobytes().hex() for u in ids],
    )
    out["four"] = tails(bank, ids, 7, 4, reverse)
    out["direct"] = tails(bank, ids, 18, 128, reverse, True)
    out["indirect"] = tails(bank, ids, 7, 256, reverse, True)
    # Select the dose solely from the local sequence on 7's serial copy.
    receipt = 3 + out["incoming"][3].index(18)
    bits, cost = P["readings"](
        [bytes.fromhex(w[3]) for w in out["indirect"]], 2, receipt
    )
    t, *_ = P["infer"](*P["at_y"](bits, cost), True)
    dose, _ = P["predict"](t)
    out["work"] = [tails(bank, ids, u, dose, reverse) for u in WATCH]
    return out


def collect():
    rows = []
    for payer, priority, depth in product((19, 21), (False, True), range(4)):
        ids, a = opening(payer, priority, depth)
        row = run(ids, a, False)
        assert row == run(ids, a, True)
        rows.append(row)
    return json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")
    raw = collect()
    file = HERE / "books.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(compress(raw, compresslevel=6, mtime=0))
    assert decompress(file.read_bytes()) == raw
    print("16 releases. Both traversals and all copies agree.", sha256(raw).hexdigest())
