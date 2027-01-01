"""One date per intake close at 5, 44 and 46. Test all eight q97 suffixes."""

from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from runpy import run_path

B = run_path(str(Path(__file__).resolve().with_name("bands.py")))
R = B["R"]

# Outside reader, second reader, radicand, then lower and upper endpoints
# in each book. (a,b) denotes a + b sqrt(radicand).
PAIRS = (
    (5, 44, 15, ((3, 0), (0, 1)), ((0, 1), (5, 0))),
    (5, 46, 2, ((1, 0), (2, 0)), ((1, 0), (2, 0))),
    (46, 44, 14, ((21, 0), (0, 7)), ((0, 6), (28, 0))),
)
# Trial modulo four, enclosing closes with gap count, enclosed closes with count.
CLOSES = (
    (2, (44, 148, 151, 3), (5, 253, 258, 5)),
    (2, (5, 258, 259, 1), (44, 151, 152, 1)),
    (2, (5, 258, 259, 1), (46, 188, 190, 2)),
    (2, (46, 187, 188, 1), (5, 256, 258, 2)),
    (0, (44, 140, 146, 3), (46, 178, 183, 4)),
    (2, (46, 164, 173, 6), (44, 130, 137, 7)),
)


def intake_books(data, row):
    words, _, _, receipt = data
    books = {}
    for v in B["READERS"]:
        assert row["start"][str(v)][2] == 1
        word = words[v]
        books[v] = [
            (v, j)
            for j, (incoming, _) in enumerate(word)
            if incoming and (j + 1 == len(word) or not word[j + 1][0])
        ]
        assert books[v] == sorted(
            key for (u, _), key in receipt.items() if u == v and key in books[v]
        )
    return books


def lower(data, books, arm):
    _, pred, _, receipt = data

    def endpoints(v, first, last, count):
        p, q = receipt[v, first], receipt[v, last]
        assert books[v].index(q) - books[v].index(p) == count
        return p, q

    earlier = R["H"]["earlier"]
    for ticket, outer, inner in CLOSES:
        if arm == ticket:
            p, q = endpoints(*outer)
            r, s = endpoints(*inner)
            assert earlier(pred, p, r) and earlier(pred, s, q)
    if arm in (1, 2):
        chain = B["B"] if arm == 1 else B["MOVED_A"]
        keys = [receipt[label] for label in chain]
        assert all(key in books[key[0]] for key in keys)
        assert all(earlier(pred, p, q) for p, q in pairwise(keys))
        # The B and moved-A chains use each intake consecutively.
        for v in books:
            indices = [books[v].index(p) for p in keys if p[0] == v]
            assert all(
                j - i == last - first
                for (i, j), (first, last) in zip(
                    pairwise(indices),
                    pairwise(c for u, c in chain if u == v),
                    strict=True,
                )
            )


def pair_witness(pred, books, d, bands):
    edges = {k: [] for k in pred}
    for q, parents in pred.items():
        for p in parents:
            edges[p].append((q, 0, 0))
    for v, (lo, hi) in bands.items():
        for p, q in pairwise(books[v]):
            edges[p].append((q, *lo))
            edges[q].append((p, -hi[0], -hi[1]))
    dates = B["solve"](edges, d)
    for q, parents in pred.items():
        for p in parents:
            assert not B["greater"](dates[p], dates[q], d)
    for v, (lo, hi) in bands.items():
        for p, q in pairwise(books[v]):
            gap = B["difference"](dates, p, q)
            assert not B["greater"](lo, gap, d)
            assert not B["greater"](gap, hi, d)


def main():
    for name, digest in (
        ("source", "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"),
        (
            "listener",
            "bc07894a9859948aa952ee97e005210f9cc8ecfc1738e63f0a5214dfaa78dd9c",
        ),
    ):
        path = R["LOOPS"] / (name + ".json.gz")
        assert sha256(path.read_bytes()).hexdigest() == digest
    sizes = []
    largest = events = 0
    for i, panel in enumerate(R["H"]["panels"]()):
        data = R["read"](panel)
        pred = data[1]
        events += len(pred)
        books = intake_books(data, panel[1])
        sizes.append(tuple(len(book) for book in books.values()))
        lower(data, books, i % 4)
        for row in B["certificates"](i % 4 == 2):
            largest = max(largest, B["check"](pred, books, *row))
        for a, b, d, first, second in PAIRS:
            pair_witness(pred, books, d, {a: first, b: second})
    assert sizes == [(52, 49, 54), (54, 52, 54), (56, 53, 53), (57, 49, 53)] * 2
    assert events == 78080 and sum(sum(s) - 3 for s in sizes) == 1248
    assert 500 <= largest <= 2600
    print("78080 entries, 1248 intake gaps, both priorities")
    print(
        "Three clocks and drift endpoints verified, strict perturbation maximum",
        largest,
    )
    print("Sharp pair thresholds: sqrt(5/3), 2, sqrt(14)/3")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
