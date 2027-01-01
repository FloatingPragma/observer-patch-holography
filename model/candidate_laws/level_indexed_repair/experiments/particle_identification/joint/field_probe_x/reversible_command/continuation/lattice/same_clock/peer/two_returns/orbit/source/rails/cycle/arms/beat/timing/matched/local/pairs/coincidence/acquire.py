"""Four disjoint exchanges on matched native releases."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))["BASE"]
ARM = run_path(str(HERE.parents[5] / "acquire.py"))
EXTRA = {
    2: [129, 64, 134, 71, 133, 35, 100, 56, 125, 63],
    202: [19, 6, 34, 17, 57, 23, 38, 40, 61, 65],
}
PAID = ((6, 7), (8, 9), (11, 13), (12, 14), (16, 18), (17, 19))


def opening(level, reverse, fuel):
    app, ids = ARM["setup"](level, 2, reverse, bias=False)
    mesh = ARM["prepare"](level, stock=1, reverse_priority=reverse)
    ids = ids + EXTRA[level]
    assert len(set(ids)) == 20
    near, order = app.near.copy(), app.priority.copy()
    active, stock, hand = app.active.copy(), app.stock.copy(), app.hand.copy()
    for u in ids:
        near[u] = [v if v in ids else app.sink for v in mesh.near[u]]
        incoming = [v for v in mesh.priority[u] if v in ids]
        order[u] = -1
        order[u, : len(incoming)] = incoming
    active[ids] = True
    stock[ids] = 1
    stock[ids[:2]] += fuel
    for u, v in PAID:
        stock[ids[u]] += 2 if u in (6, 8) else 1
        hand[ids[u]] = near[ids[u]].tolist().index(ids[v])
        hand[ids[v]] = near[ids[v]].tolist().index(ids[u])
    for u, v in ((10, 11), (15, 16)):
        hand[ids[u]] = near[ids[u]].tolist().index(ids[v])
    return replace(
        app, near=near, priority=order, active=active, stock=stock, hand=hand
    ), ids


def operations(bits):
    x, y, c, d = map(int, bits)
    ops = [PAID[2 if x else 4], PAID[3 if y else 5]]
    return ops + [a for a, flag in zip(PAID[:2], (c, d), strict=True) if flag]


def trial(app, ids, ops, reverse, measure):
    b = ARM["Settlement"](app)
    lab = BASE["M"]["Lab"](b, dict(enumerate(ids)))
    lab.command([ids[i] for pair in ops for i in pair])
    assert (b.stock == app.stock).all()
    work = []
    if measure:
        work = [BASE["work"](b, ids, i) for i in range(20)]
        for i in (2, 3):
            while b.debit[ids[0]] < 3 * i:
                assert not b.settled
                b.advance(limit=1, reverse=reverse)
            assert b.debit[ids[0]] == 3 * i
            work.append(BASE["work"](b, ids, 1))
    b.advance(reverse=reverse)
    assert b.settled and (b.stock[ids] == 1).all()
    words = [b.words(i).tobytes().hex() for i in ids]
    stamps = [b.front[k, : b.credit[u]].tolist() for k, u in enumerate((0, app.bea))]
    return words, stamps, work


def panel(level, reverse, fuel):
    app, ids = opening(level, reverse, fuel)
    data = {}
    for bits in product("01", repeat=4):
        row = data["".join(bits)] = {}
        pairs = operations(bits)
        for i, v in enumerate(ids):
            if v % 2 == 0:
                continue
            opened = replace(app, bea=v)
            r = trial(opened, ids, pairs, False, i == 1)
            assert r == trial(opened, ids, pairs[::-1], True, i == 1)
            words, marks, work = r
            assert row.setdefault("words", words) == words
            row[str(i)] = marks
            if work:
                row["work"] = work
    print(level, reverse, fuel, flush=True)
    return dict(
        level=level,
        reverse=reverse,
        fuel=fuel,
        ids=ids,
        near=app.near[ids].tolist(),
        priority=app.priority[ids].tolist(),
        stock=app.stock[ids].tolist(),
        hand=app.hand[ids].tolist(),
        sink=app.sink,
        rows=data,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only creates a missing archive.")
    cases = [panel(*p) for p in product((2, 202), (False, True), (32, 1024))]
    raw = json.dumps(cases, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
    print(sha256(raw).hexdigest())
