"""Replay the full-book clock comparison in REVERSALS.md."""

from collections import Counter
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DIGEST = "0630ab69a6d5c122f6be1cd7e03d1922b6ddc6a634e8b7c7cb4e97803ce893e2"
A, B, R = 1348, 1128, 1235
F, G = 1140, 1021
READERS = (A, B, R)
EXPECTED = {F: ([62, 68, 82], [70, 74, 80]), G: ([35, 41, 43], [3, 7, 47])}


def contacts(path, u):
    return [i for i, v in enumerate(path) if v == u]


def payers(path, u):
    return [path[i - 1] for i in contacts(path, u)]


def walk(links, doors, home):
    path = []
    u = home
    while u in links:
        path.append(u)
        k = doors[u]
        doors[u] = (k + 1) % 3
        u = links[u][k]
    return path


def classify(links, initial):
    # The input filter refers only to the contacts A and B record.
    groups = {A: [], 1124: []}
    for home in links:
        if home in READERS:
            continue
        path = walk(links, initial.copy(), home)
        if payers(path, A) != [1469, 1465, R] or payers(path, B) != [R, 1025, 1239]:
            continue
        first = payers(path, R)[0]
        groups[first].append(home)
        assert [u for u in path if u in (A, B)] == (
            [A, A, B, B, B, A] if first == A else [B, B, A, A, A, B]
        )
    assert groups == {A: [1140, 1239, 1247, 1481, 1604, 1735], 1124: [1021, 1124]}


def rotation(law, links, sink, hand, books):
    fill, k = run_path(str(HERE / "acquire_reversal.py"))["restoration"](links)
    assert len(k) == len(links) == 6426 and sum(k.values()) == 133206
    assert sum(fill.values()) == 1198 and k[A] == 42 and k[B] == 45
    assert not set(fill).intersection((A, B))
    joint = {732: 8192, 2124: 8192}
    law["audit"](links, hand, sink, books, joint)
    after = {}
    for u, (i, j, h) in links.items():
        inc = [k[u]] * 3 + [k[i], k[j], k[h]]
        after[u] = [a + b for a, b in zip(books[u], inc, strict=True)]
    # Check all balances and the last-door forest for the whole experiment.
    law["audit"](
        links, hand, sink, after, Counter(joint) + Counter([F, G]) + Counter(fill)
    )
    return after


def audit_words(links, rev, books, u, words):
    n = sum(books[u])
    assert n <= len(words)
    row = Counter(v % 8 for v in words[:n])
    slots = sorted(links[u], reverse=rev)
    assert [row[i] for i in range(3)] == books[u][:3]
    assert [row[3 + slots.index(v)] for v in links[u]] == books[u][3:]
    return n


def trial(links, initial, rev, blocks, first, second, words, arm):
    assert len(blocks) == 2
    for j, block in enumerate(blocks):
        doors = initial.copy()
        home = (F, G)[arm ^ j]
        pos = first if j == 0 else second
        (lead, _), (follow, _) = block
        assert (len(lead), len(follow)) == ((422, 769) if home == F else (393, 798))
        for (path, msgs), s in zip(block, (home, G if home == F else F), strict=True):
            assert path == walk(links, doors, s)
            assert not set(path).intersection((0, 5))
            for u, carried in zip(READERS, msgs, strict=True):
                assert [m[0] for m in carried] == payers(path, u)
                assert all(len(m) == 14 for m in carried)
        for u, stops in zip((A, B), EXPECTED[home], strict=True):
            assert contacts(lead, u) == stops and u not in follow
        assert payers(lead, R)[0] == (A if home == F else 1124)
        assert payers(lead, A) == [1469, 1465, R] and payers(lead, B) == [R, 1025, 1239]
        for idx, u in enumerate(READERS):
            at = pos[idx]
            slots = sorted(links[u], reverse=rev)
            for path, msgs in block:
                for t, (payer, mask, c0, c5, *_) in zip(
                    contacts(path, u), msgs[idx], strict=True
                ):
                    assert words[idx][at] == 8 * mask + 3 + slots.index(payer)
                    assert words[idx][at + 1] % 8 == links[u].index(path[t + 1])
                    if u in (A, B):
                        assert mask == 31 and (c0, c5) == (
                            (2198, 1879) if j == 0 else (2342, 2020)
                        )
                    at += 2
            if j == 1:
                assert at == len(words[idx])


def check():
    raw = decompress((HERE / "reversal.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    law = run_path(str(HERE / "radial.py"))
    sink, links, hand, _, _ = law["read"]()
    same, rows, _ = law["pair_data"]()
    assert links == same
    books = rows[2]
    after = rotation(law, links, sink, hand, books)
    initial = {u: (hand[u] + sum(row[:3])) % 3 for u, row in books.items()}
    classify(links, initial)
    # What can a new launch disclose after both episodes?
    common = initial.copy()
    for home in (F, G):
        walk(links, common, home)
    visits = Counter(
        walk(links, common.copy(), h).count(R) for h in links if h not in READERS
    )
    assert visits == {0: 6404, 1: 19}
    first_path = walk(links, common, F)
    second_path = walk(links, common, G)
    assert len(first_path) == 484 and len(second_path) == 1893
    assert not set(first_path).intersection(READERS)
    assert contacts(second_path, R) == [8, 80, 98, 128, 1516, 1534, 1564]
    assert contacts(second_path, A) == [73, 79, 81, 1509, 1515, 1517]
    assert contacts(second_path, B) == [9, 95, 97, 129, 1531, 1533, 1565]
    for rev, (flag, arms) in zip((False, True), json.loads(raw), strict=True):
        assert rev == flag
        left, right = arms
        assert left[0] == right[0] and len(left[0]) == 4
        assert left[2][:2] == right[2][:2] and left[2][2] != right[2][2]
        for x, y in zip(left[1], right[1], strict=True):
            assert x[0][1][:2] == y[0][1][:2]
        for arm, (_, blocks, stored) in enumerate(arms):
            words = list(map(bytes.fromhex, stored))
            first, second = (
                [
                    audit_words(links, rev, data, u, w)
                    for u, w in zip(READERS, words, strict=True)
                ]
                for data in (books, after)
            )
            assert first[:2] == [2 * 11319, 2 * 12925]
            assert second[:2] == [2 * 11445, 2 * 13060]
            trial(links, initial, rev, blocks, first, second, words, arm)
    # Product of the two angle ratios. Two full spans and two
    # second gaps per copy. Each squared angle gets its worst endpoint.
    spans = []
    for home in (F, G):
        a, b = EXPECTED[home]
        assert len(a) == len(b) == 3
        spans.append(
            (len(b) - 1, len(a) - 2) if home == F else (len(a) - 1, len(b) - 2)
        )
    (bf, af), (ag, bg) = spans
    product = Q(bf * ag, af * bg) ** 2
    assert product == 16
    e = Q(3, 5)
    assert product * ((1 - e) / (1 + e)) ** 2 == 1
    # Equal receipt increments admit affine comparisons within a pulse.
    for h, (off, rate) in [(F, (Q(5, 4), Q(1, 4))), (G, (-5, 4))]:
        x, y = EXPECTED[h]
        dates = sorted(
            list(zip(x, range(3))) + list(zip(y, [off + i * rate for i in range(3)]))
        )
        assert all(s < t for (_, s), (_, t) in zip(dates, dates[1:]))
    print(
        "Two matching complete books, reversed enclosures twice. Eight qualifying launchers."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
