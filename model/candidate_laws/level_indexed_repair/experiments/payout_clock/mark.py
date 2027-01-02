"""Identify the changed trip from a carried mask. Check the no-mark alternative."""
from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

N = run_path(str(Path(__file__).with_name("nested.py")))
F = N["F"]
I, O = N["INNER"], N["OUTER"]
NESTED = "779c30aacfa0ddd812444b322d485e47a5a4bb7b839817430740e489db4a1890"
MARK = "273c0ea46c8e9a4b2d59ef6e2f038d36ca213e82d866763eb47d1eef9d88ab01"


def replay(links, hand, sink, setting, treatment, reverse):
    """For these releases at most one label and neither reader is encountered."""
    _, i, j, k = setting
    hand = hand.copy()
    hand.update({4378: 1-i, 4455: 0 if j < 0 else 2, 4450: 2 if j > 0 else 0,
                 4425: (1, 1, 0, 2, 2)[k+2], 4527: int(k == -2), 4514: 2*int(k == 2)})
    live = {O: 2}
    if treatment != "bare":
        live[4410] = 1
        hand.update({4410: 0, 4405: 2})
    labels = Counter({4410: 0 if treatment == "muted" else 128})
    books = paid_prefix(links, hand, sink, live, labels, reverse, lambda _, paid: O in paid)
    assert set(books).isdisjoint((0, 7, 1938, 6168, 7060, 1104))
    return books


def paid_prefix(links, hand, sink, live, labels, reverse, stop):
    """Single-label sparse replay. All working registers start with one plus live."""
    books = defaultdict(bytearray)
    while live:
        incoming = defaultdict(list)
        for u, count in live.items():
            assert 0 < count <= 3
            for _ in range(count):
                d = hand[u]
                hand[u] = (d + 1) % 3
                books[u].append(d + labels[u])
                v = links[u][d]
                if v != sink:
                    incoming[v].append((u, labels[u]))
        for v, paid in incoming.items():
            for u, bits in sorted(paid, reverse=reverse):
                books[v].append(3 + sorted(links[v]).index(u) + bits)
                labels[v] |= bits
        if stop(books, incoming):
            return books
        live = {v: len(row) for v, row in incoming.items()}
    raise AssertionError("Lost both returns")


def no_placement(cases, links, opening):
    """Which even registers could have supplied a label by each named receipt?"""
    signatures = []
    for key, single, _, parallel, _ in cases:
        u, i, j, k = key
        if u != O or (i, j, k) not in ((0, 1, 1), (1, 0, 1)):
            continue
        p, q = N["serial_paths"](*key, F["unpack"](single), links, opening)
        assert len(p) == len(q) == 37 and all(v // 512 == 8 for v in q)
        assert set(p + q).isdisjoint((0, 7))
        seen, cuts = set(), []
        for v in q:
            if v % 2 == 0:
                seen.add(v)
            if v == I:
                cuts.append((len(cuts), frozenset(seen)))
        assert len(cuts) == 3
        posted = F["unpack"](parallel)
        signatures.append((p, cuts, seen, posted[I], posted[O]))
    assert len(signatures) == 2 and signatures[0] == signatures[1]


def verify(records, cases, links, hand, sink, rev):
    original = {tuple(key): (F["unpack"](parallel), raw)
                for key, _, _, parallel, raw in cases if key[0] == O}
    counts = Counter()
    saved = {}
    for treatment, rows in zip(("bare", "marked", "muted"), records, strict=True):
        assert [tuple(key) for key, _, _ in rows] == list(original)
        for key, entries, raw in rows:
            _, i, j, k = key
            books = F["unpack"](entries)
            assert books == replay(links, hand, sink, key, treatment, rev)
            base, window = original[tuple(key)]
            assert set(base) <= books.keys()
            for v, words in base.items():
                skip = 2 if treatment != "bare" and v == 4405 else 0
                assert bytes(x & 7 for x in books[v][skip:]) == words
            assert bytes(x & 7 for x in bytes.fromhex(raw)).hex() == window
            if treatment == "marked":
                saved[tuple(key)] = {v: bytes(x & 7 for x in w) for v, w in books.items()}
            elif treatment == "muted":
                assert books == saved[tuple(key)]
            else:
                assert books == base
            bit = bool(books[I][4] & 128)  # third receipt at 4452
            assert bit == (treatment == "marked" and j == 1)
            priority = sorted(links[O], reverse=rev)
            returns = [v for v in bytes.fromhex(raw)[2:] if (v & 7) >= 3]
            assert bytes((v & 128) + 3 + sorted(links[O]).index(priority[(v & 7)-3])
                         for v in returns) == books[O][2:]
            reports = [bool(v & 128) for v in returns if priority[(v & 7)-3] == 4471]
            assert reports == ([bit] if k >= i+j else [])
            if treatment == "marked":
                counts[bit, bool(reports)] += 1
    return counts


def check():
    links, hand, sink, _, _ = F["opening"]()
    scores = []
    for rev, (cases, records) in enumerate(zip(F["read"]("nested", NESTED),
                                               F["read"]("mark", MARK), strict=True)):
        no_placement(cases, links, hand)
        scores.append(verify(records, cases, links, hand, sink, bool(rev)))
    assert len(scores) == 2 and scores[0] == scores[1]
    return scores[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Third bit and same report available outside", check())
