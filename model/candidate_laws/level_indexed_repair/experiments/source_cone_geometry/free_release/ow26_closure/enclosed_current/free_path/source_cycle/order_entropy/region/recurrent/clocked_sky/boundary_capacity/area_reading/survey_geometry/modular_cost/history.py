"""Read successive paths at the same outlet without global funding order."""

from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forward.py"))
E = F["OFFSETS"]
P, OM = E["P"], E["OM"]
HOMES, PANEL, BITS = E["HOMES"], E["PANEL"], E["BITS"]
TRIALS = (((0, 0), (1, 1)), ((0, 1), (1, 0)))
DIGEST = "2d59e4872e0c6a39c0300f90f8706960055b33878aae260568fb12ed7b317941"
X = ((33, 2), (0, 1), (7, 0))
Y = ((0, 0),) + X
Z = ((7, 0),)
OUTLETS = sorted({p[-1] for p in F["Q"]})


def programs():
    def slot(a, b):
        return list([(0, 33, 7), (7, 0, 33), (33, 0, 7), (7, 33, 0)][2 * a + b])

    def prefix(a, b):
        return (
            [33]
            + slot(a, 0)
            + [0, 0, 65]
            + slot(0, b)
            + [0, 0, 65]
            + slot(1 - a, 0)
            + [0, 0, 65]
            + slot(0, 1 - b)
        )

    base = P["PLAN"]["cycle"](OM["MOVE"], OM["STARTS"], prefix(0, 0), [3] * 4)
    assert len(base) == 648 and base[:22] == prefix(0, 0)
    return {t: prefix(*t) + base[22:] for t in BITS}


def acquire():
    engine = run_path(str(HERE / "acquire.py"))["BANK"]
    words = programs()
    banks = []
    for trial in TRIALS:
        circuit = words[trial[0]] + words[trial[1]]
        banks.append(engine["acquire"]([*engine["F"]["WARM"], *circuit, *circuit]))
    return json.dumps(banks, sort_keys=True, separators=(",", ":")).encode()


def adjacent(word):
    return Counter(zip(word, word[1:] + word[:1], strict=True))


def observer(books):
    r = P["PASS"]["LOC"]["R"]
    warm = r["book"](r["WARM"])["books"]
    data = []
    for w, b in zip(warm, books, strict=True):
        assert b.startswith(w)
        data.append(b[len(w) :])
    paths = P["PASS"]["read_paths"](PANEL, data)
    streams = {e: [] for e in OUTLETS}
    for (home, k), path in sorted(paths.items()):
        assert home == path[-1][0]
        streams[path[-1]].append(path)
    for e, w in streams.items():
        assert len(w) == 432 and w[:216] == w[216:]
        streams[e] = w[:216]
    return streams


def price(streams):
    # First aggregate all six ordered pair lists, each on its own clock.
    counts = [
        sum((adjacent(w) for w in trial.values()), Counter()) for trial in streams
    ]
    same, opposite = counts
    assert same.total() == opposite.total() == 1296
    contrast = {
        (x, y): (same[x, y], opposite[x, y])
        for x, y in same.keys() | opposite.keys()
        if same[x, y] != opposite[x, y]
    }
    assert contrast == {
        (X, X): (8, 7),
        (X, Y): (1, 0),
        (X, Z): (6, 8),
        (Y, X): (0, 2),
        (Y, Z): (4, 2),
        (Z, X): (3, 2),
        (Z, Y): (2, 3),
    }

    def ratio(p):
        value = Fraction(1)
        for a, b in contrast.values():
            value *= (b + p * (a - b)) ** (a - b)
        return value

    assert ratio(Fraction(1, 2)) == Fraction(135, 196)
    assert ratio(Fraction(5417, 10000)) < 1 < ratio(Fraction(5418, 10000))
    print("Pooled pair slope and conditional entropy slope: ln(196/135) / 1296")


def audit(banks, streams):
    words = programs()
    blocks = {t: E["circuit"](w, False) for t, w in words.items()}
    books = {t: E["books"](b) for t, b in blocks.items()}
    observed = {}
    for bank, trial, w in zip(banks, TRIALS, streams, strict=True):
        E["native"](bank, blocks[trial[0]] + blocks[trial[1]], 6)
        for j, t in enumerate(trial):
            observed[t] = {e: s[108 * j : 108 * (j + 1)] for e, s in w.items()}

    for (a, b), block in blocks.items():
        assert [block[j][0] for j in (1, 7, 13, 19)] == [(0, 0, 1, 0)] * 4
        assert Counter((s, u) for s, u, _ in block) == Counter(
            {(s, u): 3 for s, u in product(OM["OPENINGS"], HOMES)}
        )
        w = observed[a, b]
        for e, lst in w.items():
            assert lst == [p for _, _, p in block if p[-1] == e]
            assert lst[-1] == observed[0, 0][e][-1]
        q = Counter(p for lst in w.values() for p in lst)
        assert len(q) == 51 and q == Counter({p: 3 * m for p, m in F["Q"].items()})
        assert F["totals"](q)[:4] == (981, 297, 189, 216)
        assert w[7, 0][:4] == [(X, Y)[a], (X, Z)[b], (X, Y)[1 - a], (X, Z)[1 - b]]
        local = books[a, b]
        for u in HOMES:
            assert local[u] == books[a if u == 33 else 0, b if u == 7 else 0][u]
            assert len(local[u]) == (486 if u == 0 else 324)
        assert (local[33][1][0] is None) == bool(a)
        assert (local[7][3][0] is None) == bool(b)

    def turns(block):
        return [
            (path[-1], F["prices"](path)[3], P["sweep"](path)) for _, _, path in block
        ]

    for b in (0, 1):
        assert turns(blocks[0, b]) == turns(blocks[1, b])

    # Every block concatenation has exactly additive pair counts.
    for e in OUTLETS:
        for i, j in product(BITS, repeat=2):
            x, y = observed[i][e], observed[j][e]
            assert adjacent(x + y) == adjacent(x) + adjacent(y)
    for u in HOMES:
        c, d = (books[i][u] + books[j][u] for i, j in TRIALS)
        assert d == (c[324:] + c[:324] if u == 7 else c)
    print(
        "Four 648-grant blocks. Identical 51 counts, local rotations and pair addition checked."
    )


def main():
    raw = gzip.decompress((HERE / "history.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    banks = json.loads(raw)
    streams = [observer(bank["books"]) for bank in banks]
    price(streams)
    audit(banks, streams)
    if sys.argv[1:]:
        assert acquire() == raw


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit(
            "Use assertions. --acquire repeats the two native acquisitions."
        )
    main()
