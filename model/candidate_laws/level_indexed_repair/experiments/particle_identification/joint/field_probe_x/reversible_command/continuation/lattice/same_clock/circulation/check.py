"""Two grounded circulations read from three neighbours without N's book."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import combinations, pairwise, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "replay.py"))
N, W, P, Z = R["LAB"]["CREW"]
LEAVES = W, P, Z
LATER = "acfd1a63fc215c22225a95987473d9c1b24397bea46020800105cfe09e36dbdf"


def forecast(report):
    """Only the two counters in N's word are needed."""
    n, w, p, z = R["BY_READING"][report]
    assert sorted((w, p, z)) == [0, 0, 2]
    return (2 * (n == 1) + (p - w) // 2, 2 * (n == 2) + (z - p) // 2)


def square(x):
    return sum(k * k for k in x)


def update(previous, words, doors):
    # Each leaf book records all the payments used to compute its contribution.
    j = []
    for word, door in zip(words, doors, strict=True):
        j.append(sum(2 if k >= 3 else -2 if k == door else 1 for k in word))
    return tuple(a + b - c for a, (b, c) in zip(previous, pairwise(j), strict=True))


def blocks(tickets):
    """Split the audited ledger at the buyer cuts. Never used to score new words."""
    words = [bytearray() for _ in LEAVES]
    purchases = 0
    for u, v, issue, receipt, *_ in tickets:
        if u == N:
            words[LEAVES.index(v)].append(receipt)
        else:
            words[LEAVES.index(u)].append(issue)
            if v == N:
                continue
            purchases += 1
            if (purchases - 1) % 28:
                continue
            yield tuple(map(bytes, words))
            words = [bytearray() for _ in LEAVES]
    assert not any(words)


def train(tickets, doors):
    groups = defaultdict(list)
    first, *rest = blocks(tickets)
    previous = update((0, 0), first, doors)
    assert previous == (1, 0) and len(rest) == 144
    for chunk in rest:
        after = update(previous, chunk, doors)
        groups[previous].append((chunk, after))
        previous = after
    assert len(groups) == 9 and all(len(row) == 16 for row in groups.values())
    misses = set()
    for cases in groups.values():
        for (x, i), (y, j) in combinations(cases, 2):
            assert any(
                not (a.startswith(b) or b.startswith(a))
                for a, b in zip(x, y, strict=True)
            )
            for a, b in combinations(range(3), 2):
                if x[a] == y[a] and x[b] == y[b] and square(i) != square(j):
                    misses.add((a, b))
    assert len(misses) == 3
    return first, groups


def read_leaves(books, doors, first, groups):
    # The current pair picks the codebook. No counter, next start or ticket
    # order from the longer tour is passed to this reader.
    pos = [0, 0, 0]
    current = (0, 0)
    series, chunks = [], []
    while any(i < len(w) for i, w in zip(pos, books, strict=True)):
        menu = [first] if not series else [x for x, _ in groups[current]]
        (chunk,) = (
            x
            for x in menu
            if all(
                w.startswith(part, i) for w, part, i in zip(books, x, pos, strict=True)
            )
        )
        current = update(current, chunk, doors)
        series.append(current)
        chunks.append(chunk)
        pos = [i + len(part) for i, part in zip(pos, chunk, strict=True)]
    assert pos == list(map(len, books))
    return series, chunks


def moments(groups):
    # Learn the one-step transfer from the short ledger.
    grid = tuple(product(range(3), repeat=2))
    assert set(groups) == set(map(forecast, grid))
    for s, t in product(grid, repeat=2):
        assert sum(r == forecast(t) for _, r in groups[forecast(s)]) == 1 + 2 * (
            s[0] == t[0]
        ) + (s == t)
    q = [square(forecast(x)) for x in grid]
    mean = F(sum(q), 9)
    var = sum((x - mean) ** 2 for x in q) / 9
    slow = sum((F(sum(q[i : i + 3]), 3) - mean) ** 2 for i in (0, 3, 6)) / 3
    w = slow / var
    assert (mean, var, w) == (4, F(98, 9), F(16, 49))
    pred = tuple(w * F(7, 16) ** k + (1 - w) * F(1, 16) ** k for k in (1, 2))
    assert pred == (F(145, 784), F(817, 12544))
    assert pred[1] > pred[0] ** 2 and 2 * pred[0] ** 2 - 1 < 0
    return mean, var, pred


def check():
    short = R["panel"]()
    train_data = json.loads(decompress((HERE.parent / "records.json.gz").read_bytes()))
    raw = decompress((HERE.parent / "later.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == LATER
    test_data = json.loads(raw)
    _, more, _ = R["TEST"]["local_reader"]()
    code = R["table"]()
    for mount, lab in R["LAB"]["read"]("books.json.gz").items():
        doors = tuple(lab["chart"][str(leaf)][0].index(N) for leaf in LEAVES)
        first, groups = train(train_data[mount]["tickets"], doors)
        mean, var, pred = moments(groups)
        assert len(short[mount]) == 144
        row = test_data[mount]
        words = row["words"]
        answers = tuple(R["decode"](bytes.fromhex(words[str(N)]), code))
        expected = [forecast(R["reading"](R["BEGIN"]))] + [
            forecast(R["reading"](s)) for s, _ in answers
        ]
        measured, chunks = read_leaves(
            tuple(bytes.fromhex(words[str(v)]) for v in LEAVES), doors, first, groups
        )
        assert measured == expected and len(measured) == 2306
        # After comparison, audit the cuts, command census and all contact ordinals.
        tickets = []
        full = R["audit"](lab, row, test_data["pairs"], answers, more, ledger=tickets)
        assert chunks == list(blocks(tickets))
        assert {
            (s, d, e, f, g) for (s, d, e, *_), (_, f, g, *_) in pairwise(full)
        } == set(product(R["CUTS"], *([R["SITES"]] * 4)))
        values = list(map(square, measured))
        triples = Counter(zip(values[:-2], values[1:-1], values[2:], strict=True))
        assert triples == Counter({(z, y, x): n for (x, y, z), n in triples.items()})
        for prev, hits in ((9, 6), (10, 10)):
            assert (
                sum(n for (x, y, _), n in triples.items() if (x, y) == (prev, 5)) == 64
            )
            assert triples[prev, 5, 10] == hits
        q = [v - mean for v in values]
        assert all(sum(q[j : j + 2304]) == 0 for j in (0, 1, 2))
        actual = tuple(
            sum(q[i] * q[i + k] for i in range(2304)) / (2304 * var) for k in (0, 1, 2)
        )
        assert actual == (1, *pred)
        print(
            mount, len(measured) - 1, "later reports, normalized correlations", *actual
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
