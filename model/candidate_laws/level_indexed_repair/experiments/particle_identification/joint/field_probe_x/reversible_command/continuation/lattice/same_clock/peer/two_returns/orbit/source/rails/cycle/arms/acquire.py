"""Two neighbours, four funded return paths, no sign masks or ticket labels."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if (p / "service.c").exists())
sys.path.insert(0, str(LAW))
from continuation import reserve, advance_reserved  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402


def setup(level, side, reverse, bias=True):
    a = prepare(level, stock=1, reverse_priority=reverse)
    n = a.near.tolist()
    p = 0
    h = next(v for v in n[p] if v != a.sink)
    ids = [p, h]
    hand = np.zeros_like(a.hand)
    for u, peer in ((p, h), (h, p)):
        hand[u] = n[u].index(peer)
        for v in n[u]:
            if v == peer:
                continue
            hand[v] = n[v].index(u)
            t = n[v][(hand[v] + side) % 3]
            hand[t] = n[t].index(v)
            ids.extend([v, t])
    assert a.sink not in ids and len(set(ids)) == 10
    assert sum(v in ids for u in ids for v in n[u]) == 18
    active = np.zeros_like(a.active)
    active[ids] = True
    near = np.full_like(a.near, a.sink)
    priority = np.full_like(a.priority, -1)
    for u in ids:
        near[u] = [v if v in ids else a.sink for v in n[u]]
        peers = [v for v in a.priority[u] if v in ids]
        priority[u, : len(peers)] = peers
    stock = active.astype(np.int32)
    stock[[p, h]] += 1024
    if bias:
        stock[[ids[4], ids[9]]] += 2
    app = replace(
        a,
        bea=h,
        near=near,
        priority=priority,
        hand=hand,
        stock=stock,
        active=active,
        mask=np.zeros_like(a.mask),
        sources=[],
    )
    return app, ids


def run(a, ids, word, reverse):
    p, h = ids[:2]
    b = Settlement(a)
    if word:
        doses = []
        budget = Counter()
        for symbol in word:
            step = int(symbol) if symbol != "-" else -1
            dose = dict(
                zip(ids[6:], (2 + step, 2 - step, 2 - step, 2 + step), strict=True)
            )
            doses.append(dose)
            budget.update(dose)
        b = reserve(b, budget)
        for turn, dose in enumerate(doses, 1):
            b.advance(limit=128, reverse=reverse)
            # Gate by each operator's own incoming ordinal.
            for u, v in [(h, p), (p, h), (ids[6], h), (ids[8], h)]:
                mark = 3 + list(a.priority[u]).index(v)
                assert b.words(u).tolist().count(mark) == 64 * turn
            assert b.debit[h] == 192 * turn
            advance_reserved(b, dose, limit=0)
    b.advance(reverse=reverse)
    assert b.settled and int(b.stock[a.sink]) == int(a.stock[ids].sum()) - len(
        ids
    ) + 8 * len(word)
    assert all(b.stock[v] == 1 for v in ids)
    for x, y in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(x, y)
    return dict(
        words=[b.words(v).tobytes().hex() for v in ids],
        front=[b.front[i, : b.credit[u]].tolist() for i, u in enumerate((p, h))],
    )


def acquire(level, side, rev, bias):
    a, ids = setup(level, side, rev, bias)
    rows = {}
    words = ["".join(w) for w in product("01", repeat=4)] + ["----", "1-1-", ""]
    for w in words if bias else ["", "1111"]:
        row = run(a, ids, w, False)
        assert row == run(a, ids, w, True)
        rows[w] = row
    return dict(
        level=level,
        side=side,
        priority_reversed=rev,
        bias=bias,
        ids=ids,
        names=[a.address(u) for u in ids],
        near=a.near[ids].tolist(),
        priority=a.priority[ids].tolist(),
        sink=a.sink,
        hand=a.hand[ids].tolist(),
        stock=a.stock[ids].tolist(),
        rows=rows,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Keep assertions. --record writes a new archive.")
    for level in (2, 202):
        entries = []
        for side, rev, bias in product((1, 2), (False, True), (True, False)):
            rec = acquire(level, side, rev, bias)
            print(level, side, rev, bias, rec["ids"], len(rec["rows"]), flush=True)
            entries.append(rec)
        raw = json.dumps(entries, sort_keys=True, separators=(",", ":")).encode()
        out = HERE / f"arms{level}.json.gz"
        if sys.argv[1:]:
            with out.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(out.read_bytes()) == raw
        print(level, sha256(raw).hexdigest(), flush=True)
