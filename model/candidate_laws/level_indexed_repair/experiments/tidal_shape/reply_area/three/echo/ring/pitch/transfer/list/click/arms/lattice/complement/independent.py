"""An exact gap reflection comparison under independent worker choices."""

from collections import Counter
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "check.py"))
SITES = range(4)


def measured():
    # Use the same registered opening at each priority. Check each observed shift.
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == C["SHA"]
    registered = {tuple(v): k for k, v in C["B"]["openings"]().items()}
    table = {}
    seen = set()
    for pr, opening, log, words in json.loads(raw):
        b = tuple(map(bytes.fromhex, words))
        assert C["P"]["triggers"](b, pr, C["B"]["PULSES"]) == log
        k = registered[tuple(opening)]
        assert (pr, k) not in seen
        seen.add((pr, k))
        observed = C["B"]["readings"](b)
        assert table.setdefault(k, observed[0]) == observed[0]
        for pulse, x in zip(C["B"]["PULSES"], observed[1:], strict=True):
            k = C["C"]["label"](k, pulse)
            assert table.setdefault(k, x) == x
    assert len(seen) == 160 and len(table) == 80
    return table


def paths(table, one_first):
    # Each of the three choices is uniform on six workers with replacement.
    move = {k: [C["C"]["label"](k, (i,)) for i in C["IDS"]] for k in table}
    back = {
        k: [C["C"]["label"](k, tuple(i for i in C["IDS"] if i != j)) for j in C["IDS"]]
        for k in table
    }
    if not one_first:
        move, back = back, move
    return Counter(
        (table[a], table[b], table[c], table[d])
        for a in table
        for b in move[a]
        for c in back[b]
        for d in move[c]
    )


def gap(words):
    assert words.total() == 80 * 6**3
    terms = Counter()
    score = Counter()
    for (a, b, c, d), n in words.items():
        for i, j, s in ((b, c, 1), (a, d, 1), (a, c, -1), (b, d, -1)):
            if i != j:
                terms[min(i, j), max(i, j)] += s * n
        w, x, y, z = map(C["z"], (a, b, c, d))
        score[(x - w) * (y - z)] += n
    assert tuple(terms[p] for p in combinations(SITES, 2)) == (
        116,
        116,
        928,
        1076,
        166,
        166,
    )
    assert score == {-1: 1770, 0: 14022, 1: 1488}
    assert Q(score[1] - score[-1], words.total()) == -Q(47, 2880)
    print(score, terms)


def det(m, k):
    return sum(
        (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1 :])
        * prod(m[i][j] for i, j in enumerate(p))
        for p in permutations(range(k))
    )


def shorter(pooled):
    pair = [[0] * 4 for i in SITES]
    change = [0, 0]
    triples = Counter()
    for (a, b, c, d), n in pooled.items():
        pair[a][b] += n
        for j, x in enumerate((b, c)):
            change[j] += n * ((a ^ x) & 1)
        triples[tuple(map(C["z"], (a, b, c)))] += n
    assert all(v % 36 == 0 for row in pair for v in row)
    m = [[v // 36 for v in row] for row in pair]
    assert m == list(map(list, zip(*m)))
    assert [det(m, i) for i in range(1, 5)] == [36, 2159, 124320, 10358784]
    print("Two windows", m, "changes at 19", change)
    assert [Q(n, pooled.total()) for n in change] == [Q(47, 120), Q(259, 720)]
    # A mixture of four stationary reversible chains. At each line give
    # weight, starting chance of 1, and the two switch probabilities.
    mix = (
        (15, 0, 0, 0),
        (16, 1, 0, 0),
        (65, Q(8, 13), Q(8, 15), Q(1, 3)),
        (224, Q(1, 2), Q(1, 2), Q(1, 2)),
    )
    rival = Counter()
    for weight, p, a, b in mix:
        assert (1 - p) * a == p * b and 1 - a - b >= 0
        transition = ((1 - a, a), (b, 1 - b))
        for i, j, k in product((0, 1), repeat=3):
            rival[i, j, k] += (
                Q(weight, 320)
                * (p if i else 1 - p)
                * transition[i][j]
                * transition[j][k]
            )
    assert all(Q(triples[w], pooled.total()) == p for w, p in rival.items())
    print("Three-window contrast matched", len(rival))


def check():
    table = measured()
    left, right = paths(table, True), paths(table, False)
    assert all(right[w[::-1]] == n for w, n in left.items())
    gap(left)
    gap(right)
    shorter(left + right)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
