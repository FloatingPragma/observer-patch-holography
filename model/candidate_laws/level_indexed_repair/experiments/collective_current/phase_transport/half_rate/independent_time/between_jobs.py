"""Ask for two real payments at both intake and outgoing boundaries of U's book."""

from collections import Counter
from copy import deepcopy
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "exterior_change.py"))
C = E["C"]
U = E["U"]


def purchase(parent, u, peers, pay):
    """Two unfunded offers, then complete the order on this copy only."""
    from continuation import advance_reserved

    bank = deepcopy(parent)
    actions = []
    for _ in range(2):
        ticket = pay(bank, u)
        actions.append(None if ticket is None else list(map(int, ticket)))
    for _ in range(actions.count(None)):
        advance_reserved(bank, {u: 1}, limit=0)
        ticket = pay(bank, u)
        assert ticket
        actions.append(list(map(int, ticket)))
    return [
        parent.words(u).tobytes().hex(),
        actions,
        [bank.words(v).tobytes().hex() for v in peers],
    ]


def scan(trial, u, peers, rev, pay):
    from continuation import reserve

    bank = reserve(trial, {u: 2})
    assert not len(bank.words(u))
    scans = []
    seen = 0
    previous = 0
    while len(scans) < 16:
        assert not bank.settled
        bank.advance(limit=1, reverse=rev)
        book = bank.words(u)
        if len(book) == previous:
            continue
        incoming = book[previous] >= 3
        if incoming:
            seen += 1
        previous = len(book)
        if seen >= 9:
            assert bool(incoming) == (len(scans) % 2 == 0)
            scans.append(purchase(bank, u, peers, pay))
    return scans


def acquire(held):
    return E["acquire"](True, held, tester=scan)


def groups(book):
    return [list(t) for inc, t in groupby(range(len(book)), lambda i: book[i] >= 3)]


def bounds(chart, books, ref, targets):
    """Open time bounds from a finite causal order with fixed receipt dates."""
    issued = {}
    received = {}
    for u, book in books.items():
        count = Counter()
        for i, k in enumerate(book):
            if k < 3:
                link = u, chart[u][0][k]
                table = issued
            else:
                link = chart[u][1][k - 3], u
                table = received
            count[link] += 1
            table[*link, count[link]] = (u, i)
    assert len(issued) + len(received) == sum(map(len, books.values()))
    fixed = {received[t]: v for t, v in ref.items()}
    edges = {node: [] for node in (*issued.values(), *received.values())}
    for x, i in edges:
        if i:
            edges[x, i - 1].append((x, i))
    for t, w in issued.items():
        if t in received:
            edges[w].append(received[t])
    incoming = {w: 0 for w in edges}
    for following in edges.values():
        for w in following:
            incoming[w] += 1
    order = [n for n in incoming if not incoming[n]]
    lower = {n: float("-inf") for n in incoming}
    for n in order:
        if n in fixed:
            assert lower[n] < fixed[n]
        for w in edges[n]:
            lower[w] = max(lower[w], fixed.get(n, lower[n]))
            incoming[w] -= 1
            if not incoming[w]:
                order.append(w)
    assert len(order) == len(incoming)
    upper = {}
    for n in reversed(order):
        upper[n] = min((fixed.get(w, upper[w]) for w in edges[n]), default=float("inf"))
    # All extra pins lie on a single chain. Their strict order, and all
    # comparisons with old pins, suffice for a simultaneous extension.
    assert all(u == U and (u, i) not in fixed for (u, i), _ in targets)
    for ((_, i), t), ((_, j), v) in zip(targets, targets[1:]):
        assert i < j and v - t == 24
    return [(lower[n] - t, upper[n] - t) for n, t in targets]


def times(q, n=8):
    chart, m, _ = E["panel"](202, 0)
    paths = E["paths"](202, 0, q)
    shift = chart[U][1].index(E["PAY"]) - chart[U][1].index(E["S"])
    ref = E["dates"](202, 0, paths, n, shift)
    # One common shift for exterior receipts. It cancels on every
    # complete path and is the same on repeated endpoint passages.
    for q0 in ref:
        if q0[1] != U:
            ref[q0] += 3
    markers = [(w, U, j) for j in range(5, n + 1) for w in (E["PAY"], E["S"])]
    g = groups(q[U])
    targets = []
    for i, mark in enumerate(markers):
        end = g[17 + 2 * i][-1]
        assert q[U][end] == E["C"]["arrivals"](chart, mark[0], U)
        assert q[U][: end + 1].count(q[U][end]) == mark[2]
        targets.append(((U, g[18 + 2 * i][-1]), ref[mark]))
    cuts = bounds(chart, q, ref, targets)
    assert all(a <= 0 and b >= 14 for a, b in cuts)
    return cuts


DIGESTS = {
    False: (
        "between_jobs",
        "7ef45dfa21b4d46e381252fbafcca46dbd77449d7e38ce2fb636527f062bde40",
    ),
    True: (
        "between_held",
        "1a0c995c9783a15cecb3e58d88db1691c0d2926e40d5fee28fb006f8fcad6c95",
    ),
}


def tickets(chart, u, q, sample, end):
    prefix, actions, books = sample
    pre = bytes.fromhex(prefix)
    assert pre == q[u][: end + 1]
    peers = chart[u][0]
    pages = dict(zip(peers, map(bytes.fromhex, books), strict=True))
    available = 2 - actions[:2].count(None)
    assert [x is None for x in actions] == [False] * available + [True] * (
        2 - available
    ) + [False] * (2 - available)
    # The first uninterrupted issue group spends the opening surplus.
    # One resident stays. Only receipts replenish U after release.
    initial = next(i for i, x in enumerate(pre) if x >= 3)
    assert initial in (1, 2)
    assert available == min(2, initial + len(pre) - 2 * C["issues"](pre))
    previous = next(x for x in reversed(pre) if x < 3)
    for j, (a, b, d, rc, n, r) in enumerate(x for x in actions if x):
        assert a == u and d == (previous + j + 1) % 3 and peers[d] == b
        assert n == C["issues"](pre) + j + 1 and rc == C["arrivals"](chart, a, b)
        if j < available:
            assert q[u][len(pre) + j] == d
        page = pages[b]
        assert page[-1] == rc and sum(t >= 3 for t in page) == r
        assert page.count(rc) == pre.count(d) + 1
        pages[b] = page[:-1]
    assert all(q[b].startswith(page) for b, page in pages.items())
    return available


def read(runs, held=False):
    name, digest = DIGESTS[held]
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == digest
    if "--renew" in sys.argv:
        assert acquire(held) == raw
    answers = {}
    for *tags, samples in json.loads(raw):
        key = tuple(tags)
        assert key not in answers and len(samples) == 16
        q = runs[key]
        lev, rev, pr, case, edit, occ = key
        chart, m, _ = E["panel"](lev, pr)
        u = m[U]
        g = groups(q[u])
        digits = []
        for i, sample in enumerate(samples):
            cut = g[17 + i]
            assert (q[u][cut[-1]] < 3) == bool(i % 2)
            actual = tickets(chart, u, q, sample, cut[-1])
            assert actual == (0 if i % 2 else min(2, len(cut)))
            digits.append(str(actual))
        answers[key] = "".join(digits)
        assert (
            "".join(str(int(d == "2")) for d in digits[::2])
            == E["word"](lev, pr, q)[8:16]
        )
    assert answers.keys() == runs.keys()
    return answers


def check():
    runs = E["load"]()
    held = E["load"](True)
    answers = read(runs)
    other = read(held, True)
    key = 202, False, 0, 1, "base", 1
    q = runs[key]
    assert [i[-1] + 1 for i in groups(q[U])[17:20]] == [27, 29, 31]
    assert list(q[U][26:31]) == [5, 1, 2, 3, 4]
    assert answers[key][:5] == "20201"
    assert answers[(*key[:-1], 0)][:5] == "20102"
    ref = E["paths"](202, 0, q)
    scores = E["forecasts"](held, ref)
    matched = {}
    limits = Counter()
    for k, v in {**runs, **held}.items():
        lev, rev, pr, c, d, o = k
        if lev != 202 or pr != 0:
            continue
        if d == "base":
            assert E["agrees"](E["paths"](lev, pr, v), ref)
            matched[k] = answers[k]
        elif k in other and all(scores[k[3:]][1:3]):
            matched[k] = other[k]
        else:
            continue
        limits.update(times(v))
    assert len(matched) == 47
    print("Jobs before top-up", Counter("".join([*answers.values(), *other.values()])))
    print("Open timing bounds", limits)
    return answers, other, matched


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--renew"]):
        raise SystemExit("Use assertions. --renew compares both native acquisitions.")
    check()
