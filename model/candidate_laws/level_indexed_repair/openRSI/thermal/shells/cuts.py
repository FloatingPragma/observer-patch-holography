"""Read the start of the next block from a single stream of local payments."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPTICS = run_path(str(HERE / "optics.py"))
H = OPTICS["H"]
D = H["D"]
S = H["S"]
METERS = {8: 3, 23: 10}
ENDS = {19: bytes((3, 1, 3, 2, 3, 0)), 40: bytes((3, 2, 3, 0, 3, 1))}


def observe(words, reverse):
    """Use the earlier slot-to-neighbour correspondence only at the reader."""
    local = {u: bytes.fromhex(w) for u, w in zip(D, words, strict=True)}
    return {
        v: bytes(S["SLOTS"][reverse, v][b - 3] == donor for b in local[v] if b >= 3)
        for v, donor in METERS.items()
    }


def check_ends(x, words):
    n = 96 + 3 * x // 26
    for (v, unit), count in zip(ENDS.items(), (n, 312 - n), strict=True):
        assert bytes.fromhex(words[list(D).index(v)]) == unit * (count // 3)


def dictionaries():
    tables = {v: {} for v in METERS}
    count = 0
    cases = []
    for x in range(0, 1041, 104):
        y = 1040 - x
        for h, k in product({0, x}, {0, y}):
            label = (x, h, k)
            for mode, rev, cmd, lane in product(
                (-1, 2), (False, True), (0, 1), (False, True)
            ):
                params = [x, y, h, k, mode]
                hands, words = H["regenerate"](lane, rev, cmd, params)
                assert hands == list(S["START"][cmd])
                inferred, _ = H["observe"](rev, words)
                assert inferred == params[:4]
                check_ends(x, words)
                for v, bits in observe(words, rev).items():
                    assert len(bits) == 3 * (96 + 3 * (x if v == 8 else y) // 26)
                    assert tables[v].setdefault(bits, label) == label
                cases.append((words, rev))
                count += 1
    assert count == 640
    return tables, cases


def horizon(table):
    """For each word check every rival giving a different answer."""
    words = sorted(table)
    required = {w: 1 for w in words}
    for a, b in combinations(words, 2):
        assert not b.startswith(a)
        if table[a] != table[b]:
            n = next(i for i, (u, v) in enumerate(zip(a, b), 1) if u != v)
            required[a] = max(required[a], n)
            required[b] = max(required[b], n)
    return required


def first_answer(table, stream):
    """Commit from a live prefix without an end notice."""
    candidates = list(table)
    for i, bit in enumerate(stream):
        candidates = [w for w in candidates if len(w) > i and w[i] == bit]
        if not candidates:
            raise ValueError("Outside the payment menu")
        label = table[candidates[0]]
        if all(table[w] == label for w in candidates):
            return i + 1, label
    raise ValueError("No answer yet")


def later(words, reverse, tables, needed):
    future = {}
    for v, bits in observe(words, reverse).items():
        i, label = first_answer(tables[v], iter(bits))
        assert i == needed[v][bits] and label == tables[v][bits]
        assert len(bits) - i > 0
        x = label[0]
        total = 96 + 3 * (x if v == 8 else 1040 - x) // 26
        # Both witnesses use outgoing code 0 to pay the adjacent end.
        book = bytes.fromhex(words[list(D).index(v)])
        cut = [j for j, t in enumerate(book) if t >= 3][i - 1]
        end = 19 if v == 8 else 40
        assert D[v][0] == end
        prediction = total - book[: cut + 1].count(0)
        future[v] = book[cut + 1 :].count(0)
        assert prediction == future[v]
    return future


def decode(table, stream):
    """No clock dates, dividers, number of blocks or matching second book."""
    answers = []
    word = bytearray()
    lengths = {len(bits) for bits in table}
    for bit in stream:
        word.append(bit)
        if len(word) in lengths and bytes(word) in table:
            answers.append(table[bytes(word)])
            word.clear()
        if len(word) >= max(lengths):
            raise ValueError("Outside the payment menu")
    if word:
        raise ValueError("Incomplete or unrecognized payment block")
    return answers


def native(tables):
    data = H["R"]["read"](HERE / "records.json.gz", OPTICS["DIGEST"])
    counts = 0
    for key, *rows in data:
        assert [p for p, *_ in rows] == list(H["exposures"]())
        streams = {v: bytearray() for v in tables}
        wanted = []
        for (x, _, h, k, _), _, words in rows:
            check_ends(x, words)
            wanted.append((x, h, k))
            for v, bits in observe(words, key[0]).items():
                streams[v].extend(bits)
            counts += 1
        for v, stream in streams.items():
            assert decode(tables[v], stream) == wanted
    assert counts == 192
    # Same donor totals, successive purchases cleared singly.
    old = H["R"]["read"](
        HERE.parent / "pulses/records.json.gz",
        "196386d8e023be701743cd8c8db9069e82018f66969e969b2826a74fbf356363",
    )
    controls = Counter()
    for key, *rows in old:
        for program, _, _, words in rows:
            x = 1040 * program.count(3) // len(program)
            check_ends(x, words)
            for v, bits in observe(words, key[0]).items():
                try:
                    labels = decode(tables[v], bits)
                except ValueError:
                    controls[v] += 1
                else:
                    assert labels == [(x, 0, 0)]
    assert controls == {8: 24, 23: 24}
    print("Single-purchase controls rejected", controls)


def triples(tables):
    panel = H["R"]["read"](
        HERE / "fronts.json.gz",
        "575e83cd6cc10c5485a3198f2675f274035e98e85c27bfed6d947eb241e4b2ea",
    )
    assert [k for k, *_ in panel] == [
        [r, 0, 0, c, 113, 118] for r in (False, True) for c in (0, 1)
    ]
    runs = Counter()
    for key, *rows in panel:
        for (a, x, b, y), _, *laps in rows:
            label = (x, x if a == 21 else 0, y if b == 38 else 0)
            assert len(laps) == (3 if a == 3 else 1)
            streams = {v: bytearray() for v in tables}
            for words, _ in laps:
                check_ends(x, words)
                for v, bits in observe(words, key[0]).items():
                    streams[v].extend(bits)
            for v, stream in streams.items():
                assert decode(tables[v], stream) == [label] * len(laps)
            runs[len(laps)] += 1
    assert runs == {3: 44, 1: 4}
    print("Native three-block runs and separate shifted blocks", runs)


def budgets():
    # Square roots are rational multiples of distinct square-free roots.
    counts = [96 + 3 * x // 26 for x in H["PLAN"]["left"]]
    assert counts == [108, 132, 144, 168, 180, 204]
    roots = [3, 33, 1, 42, 5, 51]
    assert counts == [
        a * a * b for a, b in zip([6, 2, 12, 2, 6, 2], roots, strict=True)
    ]
    for m, n in [(2, 3), (3, 4), (4, 8), (8, 49), (10, 93), (20, 912)]:
        hist = Counter(map(sum, combinations_with_replacement(counts, m)))
        assert max(hist.values()) == n
    assert 17 * 108 == 9 * 204 and 9 * 96 == 4 * 216


def check():
    tables, cases = dictionaries()
    needed = {v: horizon(t) for v, t in tables.items()}
    future = [later(words, rev, tables, needed) for words, rev in cases]
    for v, size, bound in [(8, 256, 389), (23, 275, 398)]:
        table = tables[v]
        assert len(set(table.values())) == 40
        assert len(table) == size and max(needed[v].values()) == bound
        assert min(len(w) - i for w, i in needed[v].items()) == {8: 52, 23: 50}[v]
        assert min(row[v] for row in future) == 17
        print("Observer", v, "words", size, "worst receipt", bound)
    native(tables)
    triples(tables)
    budgets()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
