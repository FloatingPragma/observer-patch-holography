"""Verify the period-pair midpoint rule and its obstructions under arbitrary weights."""

from collections import Counter
from fractions import Fraction as Q
from math import prod
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
# This reader can also run separately with --lattice=path/to/lattice.
folder = next(
    (Path(x[len("--lattice=") :]) for x in sys.argv[1:] if x.startswith("--lattice=")),
    HERE,
)
E = run_path(str(folder / "extend.py"))
L = E["L"]
P = E["P"]
SHA = "c58b13897990a7d4bfcd5bac0079ff21fc9c04a719529fe4d7284df9c1c36394"
F = ((0, 0, 1, 3), (3, 1, 2, 0), (3, 1, 2, 0), (0, 3, 3, 3))


def sequence(states):
    out = [states[0]]
    for u, w in zip(states, states[1:]):
        out.extend((F[u][w], w))
    return tuple(out)


def native():
    raw = decompress(L["BOOK"].read_bytes())
    assert sha256(raw).hexdigest() == SHA
    full = Counter()
    # Keep all seven readings of the two periods, including each midpoint.
    for row, case in zip(json.loads(raw), L["cases"](), strict=True):
        pr, k, w, log, words = row
        assert (pr, k, tuple(w)) == case
        b = tuple(map(bytes.fromhex, words))
        assert P["triggers"](b, pr, w) == log
        x, y = (L["C"]["payer"](b[i], j) for i, j in ((0, 0), (7, 1)))
        s = []
        for j in range(7):
            t = 24 + 64 * j
            v = 0
            for site, bits in enumerate((x, y)):
                window = bits[t : t + 20]
                assert window == window[:4] * 5 and sum(window[:4]) == 2
                v += int(window[:2] == window[2:4]) << site
            s.append(v)
        assert s[::2] == L["forecast"](k, w)
        assert tuple(s) == sequence(s[::2])
        full[tuple(s)] += 1
    assert len(full) == 256 and set(full.values()) == {2}
    print("512 releases, 1536 aligned triples, 256 distinct seven-window words")
    return set(full)


def recentered():
    # Reuse the previous proof's closure over both possible grant orders,
    # reading the intermediate cycle before the second pair.
    E["drift"]()
    pending = {
        (k, E["quiet"](P["FIRST"][1:7] + tuple(plan.count(v) for v in E["IDS"]), 24))
        for k, plan in enumerate(L["OPEN"])
    }
    seen = set()
    triples = set()
    while pending:
        k, s = pending.pop()
        seen.add((k, s))
        assert E["periods"](s) == k
        for move, (a, b) in enumerate(L["TOGGLE"]):
            for y in E["outcomes"](s, a):
                mid = E["periods"](y)
                for z in E["outcomes"](y, b):
                    end = E["periods"](z)
                    assert end == k ^ move and mid == F[k][end]
                    triples.add((k, mid, end))
                    if (end, z) not in seen:
                        pending.add((end, z))
    assert len(seen) == len(triples) == 16
    print("All 16 boundary configurations and all admissible grant timings")


def aligned():
    triples = {sequence((i, j)) for i, j in product(range(4), repeat=2)}
    assert triples & {t[::-1] for t in triples} == {(i, i, i) for i in range(4)}
    moving = {sequence((i, j)) for i, j in permutations(range(4), 2)}

    # Height is the longest number of further changes from each ordered pair.
    @cache
    def height(pair):
        return max((1 + height(t[1:]) for t in moving if t[:2] == pair), default=0)

    H = tuple(tuple(height((i, j)) for j in range(4)) for i in range(4))
    for u, v, w in triples:
        assert H[u][v] - H[v][w] >= int(u != w)
    assert max(map(max, H)) == 5
    path = (1, 3, 0, 0, 1, 2, 2)
    assert all(path[j : j + 3] in moving for j in range(5))
    print("Height rows", H)


def binary(full):
    # Z = 1 exactly for unequal periods. The first pair of starts puts
    # equal mass on each alignment. Every weighting gives zero to 101.
    def z(word):
        return tuple(int(i in (1, 2)) for i in word)

    aligned = {z(sequence(pair)) for pair in product(range(4), repeat=2)}
    assert aligned == {(0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 0, 0), (1, 1, 1)}
    triples = {z(word[j : j + 3]) for word in full for j in range(5)}
    assert triples == set(product(range(2), repeat=3)) - {(1, 0, 1)}
    for weights, zero, switch, expected in (
        ((1, 1, 1, 1), Q(19, 32), Q(1, 8), Q(-13, 32)),
        ((5, 2, 1, 0), Q(37, 64), Q(3, 32), Q(-11, 64)),
        ((21, 7, 3, 1), Q(145, 256), Q(5, 64), Q(-15, 256)),
    ):
        probabilities = Counter()
        for word in full:
            endpoints = word[::2]
            mass = (
                prod(
                    Q(weights[i ^ j], sum(weights))
                    for i, j in zip(endpoints, endpoints[1:])
                )
                / 4
            )
            for j in range(2):
                probabilities[z(word[j : j + 3])] += mass / 2
        assert sum(probabilities.values()) == 1
        middle = {
            (a, c): probabilities[a, 0, c] for a, c in product(range(2), repeat=2)
        }
        assert sum(middle.values()) == zero
        assert middle[1, 0] == middle[0, 1] == switch
        reflected = sum(p * (1 - 4 * a) * (1 - 4 * c) for (a, c), p in middle.items())
        assert reflected == expected == zero - 8 * switch < 0
        print("Weights", weights, "zero, change, reflection", zero, switch, reflected)


def pooled(full):
    words = {s[j : j + 4] for s in full for j in range(4)}
    symmetric = words & {w[::-1] for w in words}
    assert (len(words), len(symmetric)) == (81, 26)
    for a, b, c, d in symmetric:
        assert (a == b or b == c) and (b == c or c == d)
    # This genuinely needs another window. 010 and its reverse occur.
    assert any(w[:3] == (0, 1, 0) for w in words)
    # Pooling the two alignments can hide reversal, even for a changing process.
    # A uniform cycle of 0033 supplies all four of its rotations.
    assert all((0, 0, 3, 3, 0, 0, 3)[i : i + 4] in symmetric for i in range(4))
    print("81 four-window words, 26 admitting reversal, none with adjacent changes")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    full = native()
    recentered()
    aligned()
    binary(full)
    pooled(full)
