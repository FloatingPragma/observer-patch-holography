"""Exact reply cost at 10 after command-zero clearance. Run python3 -IBS minimal.py."""

from collections import defaultdict
from copy import deepcopy
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "warning.py"))
C = run_path(str(HERE / "cycles.py"))
D = W["D"]
START = ([0, 0], [[0, 0]] * 8, C["HAND"], 1, [i % 2 for i in D])
LIMIT = 23


def new(rev, amount):
    return W["Replay"](START, rev, 3, 0, 10, amount)


def issued(r):
    return sum(x < 3 for x in r.words[10])


def response(rev, first, follow):
    assert first + sum(n for _, n in follow) == LIMIT
    r = new(rev, first)
    for target, n in follow:
        while issued(r) < target:
            assert any(r.stock.values())
            r.step()
        assert issued(r) == target
        assert r.stock[10] == 0 and any(r.stock.values())
        r.stock[10] += n
    r.finish()
    w = bytes(r.words[3])
    assert len(w) == 26 and sum(v >= 3 for v in w) == 13
    return w


def examples(rev):
    # All three messages decoded from 3's postings 18 and 23.
    # The first posting at 3 identifies the receipt code for 10.
    for order, pair, two, other in (
        ((23, 31), (True, False), (21, 29), (True, False)),
        ((25, 31), (False, False), (18, 25), (False, True)),
        ((23, 30), (True, True), (20, 27), (True, True)),
    ):
        a, b = order
        first, after = two
        fixed = response(rev, 18, [(a, 4), (b, 1)])
        short = response(rev, first, [(after, LIMIT - first)])
        for w, wanted in ((fixed, pair), (short, other)):
            assert w[0] == 3 + W["SLOTS"][rev, 3].index(10)
            assert (w[17] >= 3, w[22] == w[0]) == wanted
    # The registered answer using only receipt or issue.
    for a, b, pair in (
        (23, 31, (True, False)),
        (25, 31, (False, False)),
        (25, 30, (False, True)),
    ):
        w = response(rev, 18, [(a, 4), (b, 1)])
        assert (w[17] >= 3, w[23] >= 3) == pair
    # A single posting with payer or destination.
    for a, b, signed in ((23, 30, 8), (25, 31, 10), (25, 30, -10)):
        w = response(rev, 18, [(a, 4), (b, 1)])
        code = w[24]
        observed = W["SLOTS"][rev, 3][code - 3] if code >= 3 else -D[3][code]
        assert observed == signed


def search(rev):
    todo = [(new(rev, n), n, 1) for n in range(1, LIMIT + 1)]
    seen = {}
    outputs = defaultdict(dict)
    while todo:
        r, n, batches = todo.pop()
        # Only these data affect the possible continuations of the book at 3.
        key = (
            tuple(r.stock.values()),
            tuple(r.hand.values()),
            r.lane,
            n,
            bytes(r.words[3]),
        )
        if seen.get(key, LIMIT + 1) <= batches:
            continue
        seen[key] = batches
        old = issued(r)
        while any(r.stock.values()):
            r.step()
            if issued(r) > old:
                # Include zero, meaning skip this payment opportunity.
                for k in range(LIMIT - n + 1):
                    runner = deepcopy(r)
                    runner.stock[10] += k
                    todo.append((runner, n + k, batches + int(k > 0)))
                break
        else:
            w = bytes(r.words[3])
            outputs[n][w] = min(outputs[n].get(w, LIMIT + 1), batches)
    assert len(seen) == 1311
    counts = [len(outputs[n]) for n in range(1, LIMIT + 1)]
    assert counts == [1] * 19 + [2] * 3 + [6]
    last = outputs[LIMIT]
    assert sorted(last.values()) == [1, 2, 2, 3, 3, 3]
    assert {len(w) for w in last} == {26}
    assert len({tuple(v >= 3 for v in w) for w in last}) == 4
    assert len({w[:22] for w in last}) == 2
    assert len({w[:23] for w in last}) >= 3
    assert len({tuple(v >= 3 for v in w[:23]) for w in last}) == 2
    assert all(
        len(set(values)) <= 2 for values in zip(*(w[:24] for w in last), strict=True)
    )
    assert len({w[24] for w in last}) == 3
    print("Reverse priority", rev, "keys", len(seen), "book counts", *counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for reverse in (False, True):
        examples(reverse)
        search(reverse)
