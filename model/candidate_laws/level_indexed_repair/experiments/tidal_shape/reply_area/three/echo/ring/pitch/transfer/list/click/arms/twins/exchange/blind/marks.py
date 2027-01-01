"""Trace carried marks separately from the reported fields in the relay journal."""

from collections import Counter, defaultdict, deque
from gzip import decompress
from hashlib import sha256
from itertools import groupby
from pathlib import Path
from runpy import run_path
from dataclasses import replace
import json
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "blind.py"))
D, IDS = R["D"], R["IDS"]
P = D["P"]


def trace(pr, b, relay):
    # Propagate a counter for each possible origin on the matched contacts.
    slots = P["slots"](pr)
    loc = [0] * 8
    marks = [[0] * 8 for _ in IDS]
    sent = defaultdict(deque)
    history = []
    reports = {40: [], 19: []}
    while True:
        old = sum(loc)
        for i, u in enumerate(IDS):
            while loc[i] < len(b[i]):
                tag = b[i][loc[i]]
                if tag < 3:
                    v = P["NEAR"][i][tag]
                    if v != 42:
                        sent[u, v].append(tuple(marks[i]))
                else:
                    src = slots[u][tag - 3]
                    if not sent[src, u]:
                        break
                    packet = sent[src, u].popleft()
                    marks[i] = list(map(max, marks[i], packet))
                    marks[i][i] += 1
                    if u in reports:
                        reports[u].append(marks[i][IDS.index(59 - u)])
                    if u == relay:
                        history.append((loc[i] + 1, src, packet, tuple(marks[i])))
                loc[i] += 1
        if sum(loc) == old:
            break
    assert loc == list(map(len, b)) and not any(sent.values())
    return history, [reports[40], reports[19]]


def views(pr, pair, b, stop):
    _, near, relay, other, side, far = D["outside"](pair)
    levels, reports = trace(pr, b, relay)
    word = b[IDS.index(relay)]
    raw = []
    running = []
    close = []
    registered = defaultdict(list)
    for entry, src, arriving, merged in levels:
        intake = 1 + len(close)
        if intake >= stop:
            break
        row = intake, entry, src
        for seq, z in [(raw, arriving), (running, merged)]:
            seq.append((*row, z[IDS.index(19)], z[IDS.index(40)]))
        for v, x in zip(IDS, merged):
            if v % 2 != relay % 2:
                registered[v].append((*row, x))
        if word[entry] < 3:
            close.append(running[-1])
    assert len(close) == stop - 1
    end = close[-1][1]
    while word[end] < 3:
        end += 1
    return (word[:end], raw, running, close, dict(registered)), reports


def collect():
    data = decompress(R["OUT"].read_bytes())
    assert sha256(data).hexdigest() == R["SHA"]
    tables = defaultdict(dict)
    for pr, pair, h, first, src, rule, m, log, raw, front, hashes in json.loads(data):
        pair = tuple(pair)
        key = pr, pair, tuple(h), first
        b = tuple(map(bytes.fromhex, raw))
        relay = D["outside"](pair)[2]
        word = b[IDS.index(relay)]
        intake = [tuple(g) for flag, g in groupby(word, lambda x: x >= 3) if flag]
        n = (
            next(j for j in range(25, 29) if len(intake[j - 1]) == 3)
            + 7
            + 4 * ((m - 23) // 3)
        )
        v, reports = views(pr, pair, b, n)
        assert reports == front
        tables[key, m][pair.index(src), rule] = v
    assert len(tables) == 40
    return tables


def first(a, b):
    assert len(a) == len(b)
    return next(((x, y) for x, y in zip(a, b) if x != y), None)


def native_prefix(A, a, idx, key, src, rev):
    pr, pair, h, first = key
    _, _, relay, _, _, _ = D["outside"](pair)
    N = A["N"]
    hand = a.hand.copy()
    stock = a.stock.copy()
    for i, v in enumerate(IDS):
        hand[idx[v]] = h[i]
        stock[idx[v]] = int(v not in pair)
    b = N["reserve"](N["Settlement"](replace(a, hand=hand, stock=stock)), [idx[src]])
    A["FUND"](b, [idx[src]], reverse=rev)
    assert b.settled and not b.credit.any() and not b.debit.any()
    x, y = map(int, (idx[first], idx[59 - first]))
    b = N["reserve"](b, {x: 600, y: 600})
    offset = (first - int(b.progress[0])) % 2
    q = int(idx[relay])
    incoming = []
    held = []
    credits = 0
    for step in range(24):
        if step < 2:
            A["FUND"](
                b, {(x, y)[step]: 600}, limit=1 + int(step == 0) * offset, reverse=rev
            )
        else:
            b.advance(limit=1, reverse=rev)
        if b.credit[q] > credits:
            # The payer does not receive in the half in which it issues.
            tags = b.words(q)[-(int(b.credit[q]) - credits) :].tolist()
            for code in tags:
                u = P["slots"](pr)[relay][code - 3]
                incoming.append((u, tuple(b.known[idx[u]].tolist())))
            held.append(tuple(b.known[q].tolist()))
            credits = int(b.credit[q])
    assert len(held) == 12
    books = tuple(b.words(idx[v]).tobytes() for v in IDS)
    return books, list(b.journal(q)), incoming, held


def native(tables):
    A = run_path(str(HERE.parent / "acquire.py"))["A"]
    setups = {}
    histories = {}
    for key in D["singles"]():
        pr, pair, h, first = key
        _, near, relay, other, side, far = D["outside"](pair)
        for i, src in enumerate(pair):
            signed, raw, _, close, allmarks = tables[key, 23][i, "A"]
            for alt in (None, near, pair[1]):
                a, b = (
                    (40, 19)
                    if alt is None
                    else tuple(sorted((relay, alt), key=lambda x: x % 2))
                )
                if (pr, a, b) not in setups:
                    setups[pr, a, b] = A["R"]["SWAP"](
                        A["R"]["A"]["apparatus"](pr), a, b
                    )
                args = A, *setups[pr, a, b], key, src
                result = native_prefix(*args, False)
                assert result == native_prefix(*args, True)
                books, entries, arrivals, held = result
                assert histories.setdefault((key, i), books) == books
                assert signed.startswith(books[IDS.index(relay)])
                if alt is None:
                    assert [
                        (s, (m40, m19)) for n, t, s, m19, m40 in raw if n <= 12
                    ] == arrivals
                    assert [(m40, m19) for n, t, s, m19, m40 in close[:12]] == held
                    assert all(
                        "latestForeignCredit" not in e and "peerFirstGateway" not in e
                        for e in entries
                    )
                    if i == 0:
                        original = entries
                    else:
                        assert entries == original
                else:
                    assert [
                        e["latestForeignCredit"]
                        for e in entries
                        if e["kind"] == "credit"
                    ] == [mark for n, t, s, mark in allmarks[alt] if n <= 12]
                    if alt == pair[1]:
                        # The first payment from this source is signed at both ends.
                        packet = next(
                            e
                            for e in entries
                            if e["kind"] == "credit" and "peerFirstGateway" in e
                        )
                        sender = books[IDS.index(alt)]
                        port = P["NEAR"][IDS.index(alt)].index(relay)
                        assert port == 0 and P["NEAR"][IDS.index(alt)][2] == 42
                        assert [x for x in sender if x < 3][:2] == [2, 0]
                        assert (
                            packet["latestForeignCredit"]
                            == 3 - i
                            == sum(x >= 3 for x in sender[: sender.index(port)])
                        )

    for pr, pair, h, first, src, rule, m, log, raw, front, hashes in json.loads(
        decompress(R["OUT"].read_bytes())
    ):
        key = pr, tuple(pair), tuple(h), first
        prefix = histories[key, pair.index(src)]
        assert all(bytes.fromhex(w).startswith(p) for w, p in zip(raw, prefix))
        assert all(len(prefix[IDS.index(u)]) < t for u, t, g in log)
    print(
        "All 240 archived releases match the early native prefixes. Both traversals, three registrations."
    )


def check():
    tables = collect()
    counts = Counter()
    for (key, m), panel in tables.items():
        pr, pair, h, order = key
        home, near, relay, other, side, far = D["outside"](pair)
        a, b = panel[0, "A"], panel[1, "A"]
        assert all(panel[i, "A"] == panel[i, rule] for i in (0, 1) for rule in "BC")
        assert a[0] == b[0] and a[3] == b[3]
        x, y = first(a[1], b[1])
        assert x[:3] == y[:3] and x[2] == pair[1]
        assert x[3 + int(home == 40)] != y[3 + int(home == 40)]
        assert x[3 + int(home == 19)] == y[3 + int(home == 19)]
        counts[x[0]] += 1
        order = P["slots"](pr)[relay]
        earlier = order.index(pair[1]) < order.index(other)
        assert (a[2] != b[2]) == earlier
        assert (a[4][near] != b[4][near]) == earlier
        assert a[4][far] == b[4][far] and a[4][other] == b[4][other]
        u, v = first(a[4][pair[1]], b[4][pair[1]])
        assert u[0] in (5, 6, 7) and u[2] == v[2] == pair[1]
        assert (u[-1], v[-1]) == (3, 2)
        assert u == next(row for row in a[4][pair[1]] if row[2] == pair[1])
        if tuple(h) == tuple(map(int, "00020101")):
            assert (x, y) == ((7, 14, 38, 1, 2), (7, 14, 38, 0, 2))
            assert u == (7, 14, 38, 3) and v == (7, 14, 38, 2)
    assert counts == {6: 8, 7: 16, 9: 8, 10: 8}
    print(
        "40 equal signed relay prefixes and intake maxima. Incoming values first differ by intake",
        counts,
    )
    print(
        "With source registration the relay reads 3 vs 2 on the first direct receipt, all 40 comparisons."
    )
    if "--native" in sys.argv:
        native(tables)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
