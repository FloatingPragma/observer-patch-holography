"""Have 22 choose the last grant from its own live journal. Native replay."""

from collections import Counter
from dataclasses import replace
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from continuation import advance_reserved as advance, reserve  # noqa: E402
from engine import Settlement, prepare  # noqa: E402

W = 35
BITS = (0, 1)
DIGEST = "80403236aa5fa293cd883eccea52f5030c5fdb6e4099f787cd1e5267a4e8bc6d"


def register(base):
    """Move both lanes of home 11 to the first slots. Keep worker 11 as Bea."""
    p = np.arange(base.sink + 1, dtype=np.int32)
    p[:2], p[22:24] = [22, 23], [0, 1]
    names = base.names.copy()
    names[0], names[11] = names[11], names[0]

    def contacts(array):
        rows = array[p]
        return np.where(rows < 0, -1, p[rows])

    new = replace(
        base,
        names=names,
        sources=[int(p[u]) for u in base.sources],
        near=contacts(base.near),
        priority=contacts(base.priority),
        **{key: getattr(base, key)[p] for key in ("hand", "mask", "active", "stock")},
    )
    assert new.bea == base.bea == 11
    assert all(base.address(u) == new.address(p[u]) for u in range(base.sink))
    assert all(p[p[u]] == u and p[u] % 2 == u % 2 for u in range(len(p)))
    return new, p


def choose(local, sender, invert):
    """Only 22's journal since release, W's address and the requested relation."""
    n = sum(r["kind"] == "credit" and r["peer"] == sender for r in local)
    assert n >= 31 and n % 2 == 1
    offset = 9 * (n - 31)
    first = int(local[117 + offset]["kind"] == "credit")
    earlier = local[260 + offset]["latestForeignCredit"]
    later = local[262 + offset]["latestForeignCredit"]
    assert later - earlier in (3, 4)
    donor = later - earlier - 3
    return first ^ donor ^ invert


def alone(rows, ordinal):
    for i, event in enumerate(rows):
        if event["kind"] == "credit":
            ordinal -= 1
            if not ordinal:
                assert 0 < i < len(rows) - 1
                return int(rows[i - 1]["kind"] == rows[i + 1]["kind"] == "debit")
    raise AssertionError("Missing requested receipt")


def stopped(parent, p, k, t, a, b, reverse):
    # Compact slots 22 and 23 are now donors 0 and 1. No credit for the
    # final intervention is even reserved until the local choice is made.
    n = 96 + 6 * k
    bank = reserve(parent, {22: n + a, 23: n + b, 25: 1, 3: 1, W: 3})

    def lengths():
        return (bank.credit + bank.debit)[p[:38]]

    def pages(start):
        return [bank.words(p[u])[start[u] :].tobytes() for u in range(38)]

    def until(read, target):
        while read() < target:
            assert not bank.settled
            advance(bank, limit=1, reverse=reverse)
        assert read() == target

    before = lengths()
    for u in (25, 3):
        advance(bank, [u], reverse=reverse)
        assert bank.settled
    prep, start = pages(before), lengths()
    w0 = int(bank.credit[W])
    d0 = bank.debit[22:24].copy()
    advance(bank, {22: n, 23: n}, limit=0)
    until(lambda: int(bank.credit[W]) - w0, t + 6 * k)
    advance(bank, {W: 3}, limit=0)
    for i, dose in enumerate((a, b)):
        until(lambda i=i: int(bank.debit[22 + i] - d0[i]), 300 + 21 * k)
        if dose:
            advance(bank, {22 + i: dose}, limit=0)
    incoming = 251 + bank.priority[0].tolist().index(W)
    until(lambda: bank.words(0)[start[22] :].tobytes().count(incoming), 31 + 2 * k)
    local = list(bank.journal(0))[1 + start[22] :]
    return bank, local, start, prep


def trial(parent, p, k, t, a, b, invert, reverse):
    bank, local, start, prep = stopped(parent, p, k, t, a, b, reverse)
    address = bank.a.address
    c = choose(local, address(W), invert)
    if c:
        bank = reserve(bank, {0: 1})
    advance(bank, {0: 1} if c else (), reverse=reverse)
    assert bank.settled and not bank.remaining

    # Score only after completing the run.
    w = list(bank.journal(W))[1 + start[W] :]
    x, y = (alone(w, i + 6 * k) for i in (45, 89))
    assert y == (x ^ invert) == (a ^ c)
    assert len(local) == 266 + 18 * k
    first = local[117 + 18 * k]
    assert (first["kind"] == "credit") == bool(x) == (t == 39)
    assert first["peer"] in ([address(W), address(13)] if x else [address(21)])
    assert [local[i]["peer"] for i in (-6, -4)] == [address(21), address(13)]
    assert local[-6]["latestForeignCredit"] == 316 + 15 * k
    assert local[-4]["latestForeignCredit"] == 319 + 15 * k + a
    (at,) = [r for r in local[-2:] if r["peer"] == address(W) and r["kind"] == "credit"]
    assert (
        at["latestForeignCredit"]
        == local[-1]["latestForeignCredit"]
        == 319 + 15 * k + a
    )
    assert list(bank.journal(0))[1 + start[22] : 1 + start[22] + len(local)] == local
    complete = [bank.words(p[u])[start[u] :].tobytes() for u in range(38)]
    return c, x, y, local, prep, complete


def check():
    results = {}
    scores = Counter()
    for f in (False, True):
        base = prepare(0, placement=1, seed=5007, stock=4, reverse_priority=f)
        renamed, p = register(base)
        old, parent = (Settlement(o).advance() for o in (base, renamed))
        assert all(
            old.words(u).tobytes() == parent.words(p[u]).tobytes() for u in range(38)
        )
        for args in product((0, 1, 4), (39, 40), BITS, BITS, BITS):
            normal = trial(parent, p, *args, False)
            assert normal == trial(parent, p, *args, True)
            k, t, a, b, invert = args
            c, x, y, local, prep, pages = normal
            key = f, k, t, a, b, c
            assert key not in results
            results[key] = local, prep, pages
            scores[invert, x, y] += 1
    assert scores == {(i, x, i ^ x): 24 for i in BITS for x in BITS}
    # Open the fixed-grant archive only after all live choices and scores.
    raw = decompress((HERE / "front.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    table, rows = json.loads(raw)
    words = list(map(bytes.fromhex, table))
    assert len(results) == len(rows) == 96
    seen = set()
    for f, k, t, a, b, c, _, cuts, prep, release, _, _ in rows:
        key = f, k, t, a, b, c
        assert key not in seen
        seen.add(key)
        local, setup, pages = results[key]
        assert setup == [words[i] for i in prep]
        assert pages == [words[i] for i in release]
        assert cuts[-1][22] == len(local)
        # Keep the same request. Changing the donor bit changes the required grant.
        other = results[f, k, t, 1 - a, b, 1 - c]
        assert pages[22][: len(local)] == other[2][22][: len(local)]
        for left, right in zip(local, other[0], strict=True):
            assert left.keys() == right.keys()
            assert all(left[q] == right[q] for q in left if q != "latestForeignCredit")
        assert local[:-4] == other[0][:-4]
        assert local[-4]["latestForeignCredit"] != other[0][-4]["latestForeignCredit"]
    print("Invert, X, Y", dict(scores))
    print("96 matching preparations and complete books, both traversal orders")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
