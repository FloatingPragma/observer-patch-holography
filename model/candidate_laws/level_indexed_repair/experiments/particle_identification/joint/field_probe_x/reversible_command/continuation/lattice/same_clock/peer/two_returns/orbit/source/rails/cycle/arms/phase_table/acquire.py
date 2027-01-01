"""Use the same ten working registers and the unmodified native service."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
P = run_path(str(HERE / "protocol.py"))


def release(a, ids, axis, pole, first, reverse):
    stock = a.stock.copy()
    start = P["opening"](axis, pole)
    stock[ids] = start
    a = replace(a, stock=stock)
    actions = P["actions"](axis, first)
    bank = Counter()
    for row in actions:
        bank.update(dict(zip(ids[2:], row, strict=True)))
    assert bank.total() == 40
    b = A["reserve"](A["Settlement"](a), bank)
    prev = 0
    for contact, row in zip(P["CUTS"], actions, strict=True):
        b.advance(limit=2 * (contact - prev), reverse=reverse)
        prev = contact
        for v, s in [(0, 1), (1, 0), (4, 0), (8, 1)]:
            incoming = 3 + list(a.priority[ids[v]]).index(ids[s])
            assert b.words(ids[v]).tolist().count(incoming) == contact
        assert b.debit[ids[0]] == b.debit[ids[1]] == 3 * contact
        A["advance_reserved"](b, dict(zip(ids[2:], row, strict=True)), limit=0)
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining
    assert b.stock[a.sink] == sum(start) - 10 + 40 and all(b.stock[v] == 1 for v in ids)
    return dict(
        stock=start,
        actions=actions,
        words=[b.words(u).tobytes().hex() for u in ids],
        front=[b.front[j, : b.credit[u]].tolist() for j, u in enumerate(ids[:2])],
    )


def collect(level, side, priority):
    a, ids = A["setup"](level, side, priority, False)
    rows = {}
    for args in P["cases"]():
        row = release(a, ids, *args, False)
        assert row == release(a, ids, *args, True)
        rows[P["name"](*args)] = row
    print(level, side, priority, len(rows), flush=True)
    return dict(
        level=level,
        side=side,
        priority_reversed=priority,
        ids=ids,
        names=[a.address(u) for u in ids],
        sink=a.sink,
        priority=a.priority[ids].tolist(),
        near=a.near[ids].tolist(),
        hand=a.hand[ids].tolist(),
        stock=a.stock[ids].tolist(),
        rows=rows,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")
    data = [collect(*args) for args in product((2, 202), (1, 2), (False, True))]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "books.json.gz"
    if sys.argv[1:]:
        with p.open("xb") as h:
            h.write(compress(raw, mtime=0))
    assert decompress(p.read_bytes()) == raw
    print(sha256(raw).hexdigest())
