"""Replay a single return and a pair of launches from signed records."""

from collections import Counter
from dataclasses import replace
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LOAD = run_path(str(HERE / "load.py"))
PLAN = "17df49773622f6af1821c90be3a94ba57032026251932a9a697d9f8bcb931cbb"
DATA = HERE / "one_payment.json.gz"
DIGEST = "f09f06120509caf70aeed329c97b985067f8d8e5487ed16b7de955f8aba88c24"
SINGLE = (1469, 1352)
PAIR = (1237, 1126, None, 1350, 1739)


def opening():
    plan = (HERE / "ONE_PAYMENT.md").read_bytes().partition(b"\n## Results")[0]
    assert sha256(plan.rstrip() + b"\n").hexdigest() == PLAN
    raw = decompress((HERE / "load.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == LOAD["DIGEST"]
    _, links, hand, _, arrays, menu = LOAD["PLAN"]["setup"]()
    for rev, trials in json.loads(raw):
        size, key, rows, _ = trials[3]
        assert (size, key) == (9, "low")
        books = dict.fromkeys(links, b"")
        for u, n, words in rows:
            books[u] = bytes.fromhex(words)[:n]
        yield rev, links, hand, arrays[9], menu["low"], books


def launches(home):
    tests = [1723] if home in SINGLE else [2118, 2118]
    return ([home] if home is not None else []) + tests + [1350]


def native():
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import advance_reserved, reserve
    from engine import Settlement
    from opening import prepare

    result = []
    for rev, links, hand, loads, low, books in opening():
        op = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert all(
            list(op.near[u]) == links[u] and op.hand[u] == hand[u] for u in links
        )
        stock = op.stock.copy()
        stock[sorted(loads)] = 0
        for back in (False, True):
            bank = Settlement(replace(op, stock=stock))
            bank.advance(reverse=back)
            assert bank.settled and not len(bank.tape)
            bank = reserve(bank, low)
            advance_reserved(bank, low, reverse=back)
            assert bank.settled and not bank.remaining
            assert all(bank.words(u).tobytes() == books[u] for u in links)
            arms = []
            for home in SINGLE + PAIR:
                b = reserve(bank, launches(home))
                steps = []
                for u in launches(home):
                    start = b.credit + b.debit
                    advance_reserved(b, {u: 1}, reverse=back)
                    assert b.settled
                    if home in SINGLE and u == 1723:
                        # Pages only fill, the two carried marks never decrease.
                        # Zero at every sender through this cut excludes even
                        # information that 1723 would have discarded on arrival.
                        around = [1723] + links[1723]
                        assert not b.page[around].any() and not b.known[around].any()
                    steps.append(
                        [
                            [int(v), b.words(int(v))[start[v] :].tobytes().hex()]
                            for v in np.flatnonzero(b.credit + b.debit > start)
                        ]
                    )
                assert not b.remaining
                arms.append([home, steps])
            if back:
                assert result[-1] == [rev, arms]
            else:
                result.append([rev, arms])
            print("Reversed intake", rev, "reversed traversal", back, flush=True)
    return result


def follow(records, u, doors, empty, links, rev):
    # After one grant a single chain is possible until it fills a vacancy.
    words = {v: iter(bytes.fromhex(w)) for v, w in records}
    assert len(words) == len(records)
    path = [u]
    while u not in empty:
        mark, port = divmod(next(words[u]), 8)
        assert port == doors[u]
        doors[u] = (port + 1) % 3
        v = links[u][port]
        slots = sorted((x for x in links[v] if x in links), reverse=rev)
        assert next(words[v]) == 8 * mark + 3 + slots.index(u)
        path.append(v)
        u = v
    empty.remove(u)
    assert all(next(w, None) is None for w in words.values())
    return path


def contacts(p, u):
    return [(i, p[i - 1]) for i in range(1, len(p)) if p[i] == u]


def neighbourhood(p, q, links):
    # Count receipts inside successively larger contact balls during
    # the two intervals numbered 3 to 4 and 4 to 5 on 1723.
    ball = {1723}
    table = []
    for _ in range(6):
        row = []
        for path in (p, q):
            a, b, c = [i for i, _ in contacts(path, 1723)[2:5]]
            row += [
                sum(u in ball for u in path[i + 1 : j + 1]) for i, j in ((a, b), (b, c))
            ]
        table.append(row)
        ball |= {w for u in ball for w in links[u]}
    assert table == [
        [1, 1, 1, 1],
        [4, 4, 4, 4],
        [7, 8, 8, 7],
        [8, 11, 11, 8],
        [8, 14, 14, 8],
        [8, 16, 16, 8],
    ]
    # The last row already includes every receipt in the two gaps.
    assert sum(table[-1][:2]) == sum(table[-1][2:]) == 32 - 8


def check_return(paths, signed, links):
    short, long = (paths[h] for h in SINGLE)
    assert long[0] == [1352] + short[0] and len(short[0]) == 12
    p, q = short[1], long[1]
    assert p[-1] == q[-1] == 1852 and len(p) == len(q) == 48
    assert Counter(zip(p, p[1:])) == Counter(zip(q, q[1:]))
    assert contacts(p, 1723) == [
        (2, 1592),
        (4, 1596),
        (8, 1856),
        (16, 1592),
        (32, 1596),
        (42, 1856),
    ]
    assert contacts(q, 1723) == [
        (2, 1592),
        (4, 1596),
        (8, 1856),
        (24, 1592),
        (32, 1596),
        (42, 1856),
    ]
    assert p[:14] == q[:14] and p[13:15] == [1352, 1469] and q[14] == 1239
    assert signed[1469][1723] == signed[1352][1723]
    assert signed[1469][1473] != signed[1352][1473]
    neighbourhood(p, q, links)
    found = []
    for path in (p, q):
        relay, incoming = contacts(path, 1473)[0]
        returns = contacts(path, 1723)
        assert len(returns) == 6
        n = next(i for i, (pos, _) in enumerate(returns, 1) if pos > relay)
        found.append((relay, incoming, n, *returns[n - 1]))
    assert found == [(18, 1596, 5, 32, 1596), (20, 1352, 4, 24, 1592)]
    print("First relay, payer, return number, return position, payer", found)


def check_pair(paths):
    assert paths[1237][0] == [1237, 1350]
    assert paths[1126][0] == [1126, 1237, 1350]
    assert len(paths[1739][0]) == 22
    assert paths[1350][0] == [1350]
    assert paths[None][0] == paths[1350][1][:-2]
    assert paths[1350][1][-3:] == [1350, 1471, 1354]
    assert paths[None][1] == paths[1350][2]
    for h in PAIR:
        p, q = paths[h][-3:-1]
        assert contacts(p, 2118) == [(2, 1975)]
        assert q[:4] == [2118, 1977, 2118, 1975]
        observed = []
        for u in (1836, 1576, 1975, 1977):
            first, second = contacts(p, u), contacts(q, u)
            observed.append((len(first), first[0][1], second[0][1]))
        count = sum(i < q.index(1836) for i, _ in contacts(q, 2118))
        assert observed[2:] == [
            (3 if h in (1126, 1739) else 2, 2118, 2118),
            (1, 1838, 2118),
        ]
        print(h, "Gaps and incoming contacts", observed, "Returns", count)
        if h in (1126, 1739):
            assert observed[:2] == [(3, 1975, 1975), (3, 1705, 1705)]
            assert count == 4
        else:
            assert observed[:2] == [(1, 1975, 1703), (1, 1705, 1453)]
            assert count == 1


def check():
    raw = decompress(DATA.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    for (rev, links, hand, loads, low, books), (flag, arms) in zip(
        opening(), json.loads(raw), strict=True
    ):
        assert rev == flag
        # Read the starting hands and holdings from the signed low records.
        issued = {u: sum(w % 8 < 3 for w in book) for u, book in books.items()}
        initial = {u: (hand[u] + issued[u]) % 3 for u in links}
        assert not loads.intersection(low)
        for u in links:
            gain = len(books[u]) - 2 * issued[u] + low.get(u, 0)
            assert gain in (0, 1) if u in loads else gain == 0
        empty0 = {u for u in loads if len(books[u]) % 2 == 0}
        assert 1350 in empty0 and len(empty0) == 79
        assert [len(books[u]) - issued[u] for u in (1723, 1473, 2118, 1836, 1576)] == [
            12,
            22,
            102,
            107,
            100,
        ]
        paths, signed, after = {}, {}, {}
        for home, (key, steps) in zip(SINGLE + PAIR, arms, strict=True):
            assert key == home
            doors, empty = initial.copy(), empty0.copy()
            paths[home] = []
            for j, (launch, rows) in enumerate(zip(launches(home), steps, strict=True)):
                path = follow(rows, launch, doors, empty, links, rev)
                paths[home].append(path)
                if not j and home is not None:
                    assert empty == empty0 - {1350}
                    after[home] = doors.copy()
                if j == 1 and home in SINGLE:
                    signed[home] = dict(rows)
            if home in SINGLE + (1237, 1126, 1739):
                fill, *tests, payment = paths[home]
                assert fill[-2:] == [1237, 1350]
                assert all(1350 not in p for p in tests)
                assert payment == [1350, 1471, 1354]
        for h in SINGLE:
            assert not set(paths[h][0]).intersection([1723, 1473])
        for h in (1237, 1126):
            assert not set(paths[h][0]).intersection([2118, 1836, 1576, 1975, 1977])
        for a, b in (SINGLE, (1237, 1126)):
            assert {u for u in links if after[a][u] != after[b][u]} == {b}
        check_return(paths, signed, links)
        check_pair(paths)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit("Enable assertions. --native repeats the acquisitions.")
    check()
    if sys.argv[1:]:
        assert native() == json.loads(decompress(DATA.read_bytes()))
