"""Infer all solo services, including silence, from simultaneous plural grants."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from runpy import run_path
from struct import Struct

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "read.py"))
S = range(38)
CLOCKS = Struct("<76q")
PAGES = Struct("<380q")


def compare(initial, near, order, start, grants, decide, measured=None):
    """One batch. Only the training oracle sees measured visit outputs."""
    seq = [bytearray() for _ in S]
    hand = [(w[-1] % 8 + 1) % 3 for w in initial]
    stock = [1 + (i in grants) for i in S]
    tick = [(len(w) - 3) // 2 for w in initial]
    known, pages = [[tuple(a) for a in field] for field in start]
    # History includes both the paid door and the whole received payload.
    past = [(i, i in grants) for i in S]
    idle = k = 0
    digest = sha256()
    packets = []
    while idle < 2:
        assert k < 10000
        if measured is not None:
            counts = Counter(measured[0][k])
            digest.update(CLOCKS.pack(*(x for row in known for x in row)))
            digest.update(PAGES.pack(*(x for row in pages for x in row)))
        sent = set()
        payers = []
        for u in range(k % 2, 38, 2):
            n = decide(past[u], None if measured is None else counts[u], stock[u], k)
            assert 0 <= n <= min(3, stock[u])
            for _ in range(n):
                d = hand[u]
                v = near[u][d]
                assert (u, v) not in sent
                sent.add((u, v))
                packets.append([u, *known[u], *pages[u]])
                payers.append(u)
                seq[u].append(248 + d)
                past[u] += (d,)
                hand[u] = (d + 1) % 3
                stock[u] -= 1
        if measured is not None:
            assert payers == measured[0][k]
        for v in range(1 - k % 2, 38, 2):
            for slot, u in enumerate(order[v]):
                if (u, v) not in sent:
                    continue
                seq[v].append(251 + slot)
                past[v] += ((3 + slot, known[u], pages[u]),)
                stock[v] += 1
                tick[v] += 1
                pages[v] = tuple(
                    a or b for a, b in zip(pages[v], pages[u], strict=True)
                )
                a, b = map(max, zip(known[v], known[u], strict=True))
                known[v] = (tick[v] if v == 0 else a, tick[v] if v == 11 else b)
        idle = 0 if sent else idle + 1
        k += 1
    if measured is not None:
        visits, words, fields = measured
        assert len(visits) == k and [w.hex() for w in seq] == words
        assert digest.hexdigest() == fields
    assert stock == [1] * 38
    return seq, packets


def check():
    pre, near, order = B["inputs"]()
    initial = pre[5007]
    raw, known, pages, batches = B["data"](
        "pairs.json.gz",
        "3d41d88bcdee6a39350d946f790fce32c646de513f9db78de744cde4584cec15",
    )
    assert list(map(bytes.fromhex, raw)) == initial
    start = (known, pages)
    assert [tuple(row[0]) for row in batches] == [*combinations(S, 2), (3, 4, 6)]
    table = {}
    pairs = set()
    pair_count = 0
    for grant, *record in batches:

        def learn(key, n, s, k):
            assert table.setdefault(key, n) == n
            return n

        compare(initial, near, order, start, grant, learn, record)
        if len(grant) == 2:
            pair_count += len(record[0])
            if grant == [36, 37]:
                pairs = set(table)

    seen = set()
    miss = []
    simple = set()
    answers = []
    packet_lists = []
    for u in S:

        def ask(key, n, s, k):
            assert n is None
            seen.add(key)
            simple.add(tuple(x if not isinstance(x, tuple) else x[0] for x in key))
            if key not in pairs:
                miss.append((u, key, k))
            # Only the plural trials supply this table.
            count = table[key]
            assert (s, count) in ((1, 0), (2, 1))
            return count

        seq, packets = compare(initial, near, order, start, [u], ask)
        answers.append(seq)
        packet_lists.append(packets)
    missing = seen - pairs
    assert len(seen) == 1363 and len(missing) == 1 and len(simple) == 696
    assert {a for a, key, k in miss} == {9}
    (key,) = missing
    assert (
        key[:2] == (25, False)
        and len(key) == 4
        and key[2][:2] == (4, (102, 99))
        and key[3] == 2
    )
    assert table[key] == 0
    assert pair_count == 44975 and len(pairs) == 15682 and len(batches[-1][1]) == 51
    assert Counter(table[k] for k in seen) == {0: 622, 1: 741}

    def local_tape(h):
        return tuple(x if not isinstance(x, tuple) else x[0] for x in h)

    assert simple <= set(map(local_tape, pairs))
    neighbours = [h for h in pairs if local_tape(h) == local_tape(key)]
    assert order[25][1] == 26 and (initial[25][-1] % 8 + 1) % 3 == 2
    print("Earlier stamps at this same paid word", Counter(h[2][1] for h in neighbours))
    print("Local marks before", known[25])
    assert {h[2][1] for h in neighbours} == {(101, 99), (100, 98)}
    assert known[25] == [98, 96]
    assert len(initial[25]) == 155 and near[25] == [26, 32, 8]
    assert [(k, packet_lists[9][k - 1][0]) for _, _, k in miss] == [(43, 5)]
    assert [p[0] for p in packet_lists[9][39:44]] == [26, 25, 8, 5, 8]
    # Worker 25's changed debit to 26 would be in the same visit as 5's to 8.
    assert packet_lists[9][39][1:] == [*key[2][1], *key[2][2]]
    print("Pair half-services", pair_count, "distinct local histories", len(pairs))
    print("Solo histories by payment count", Counter(table[k] for k in seen))
    print("Missing from pairs, tested by (3,4,6)", miss)
    print("Triple half-services", len(batches[-1][1]))
    target = B["verify"](answers, initial)
    assert (target["known"], target["pages"]) == start
    assert packet_lists == [f[2] for f in target["flights"]]
    print("All transmitted marks and pages agree.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
