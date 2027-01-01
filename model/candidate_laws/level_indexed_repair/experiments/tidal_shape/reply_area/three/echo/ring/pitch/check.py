"""Check the native books and certify the largest line without a floating transform."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import groupby, product
import json
from math import factorial
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
EXPECTED = {(7, 9): 828, (11, 14): 270, (14, 18): 273, (18, 23): 816}
SCALE = 10**8


@cache
def cosines(p):
    # Machin's identity and alternating bounds on atan. Cosine's derivative
    # has magnitude at most one. Taylor through degree 27 costs < 4^28/28!.
    def atan(n):
        return sum(F((-1) ** j, (2 * j + 1) * n ** (2 * j + 1)) for j in range(12))

    pi = F(3141592653589793, 10**15)
    mid = 16 * atan(5) - 4 * atan(239)
    assert abs(pi - mid) + F(20, 25 * 5**25) < F(1, 10**14)
    assert F(1, 10**14) + F(4**28, factorial(28)) < F(1, 2 * SCALE)

    def scaled(k):
        x = 2 * pi * min(k, p - k) / p
        return round(SCALE * sum((-x * x) ** j / factorial(2 * j) for j in range(14)))

    return tuple(scaled(k) for k in range(p))


@cache
def powers(word):
    p = len(word)
    return tuple(
        sum(a * b for a, b in zip(word, word[j:] + word[:j], strict=True))
        for j in range(p)
    )


@cache
def peak(c):
    p = len(c)
    tab = cosines(p)
    scores = sorted(
        (sum(v * tab[(j * k) % p] for j, v in enumerate(c)), k)
        for k in range(1, p // 2 + 1)
    )
    # Each score differs from SCALE times the exact power by at most sum |c|.
    assert scores[-1][0] - scores[-2][0] > 2 * sum(map(abs, c))
    return scores[-1][1]


def modes(word):
    c = powers(word)
    assert sum(word) == 0 and c[1] < 0
    assert c[0] * c[2] != 2 * c[1] ** 2 - c[0] ** 2
    return peak(c), peak(powers(tuple(d * d for d in word)))


def period(series, p):
    sequence = series[64:]
    assert sequence[p:] == sequence[:-p]
    word = tuple(a - b for a, b in sequence[:p])
    assert not any(word[j:] + word[:j] == word for j in range(1, p))
    return word


def model(start, added):
    sequence = R["signals"](R["ports"](added), start)
    return period(sequence, 51 if added else 40)


def predict(k):
    return round(F(51 * k, 40))


def prefix(rows, n, squared):
    answers = {}
    for word, k in rows.items():
        x = tuple(d * d for d in word) if squared else word
        for j in range(len(x)):
            head = (x + x)[j : j + n]
            assert answers.setdefault(head, k) == k
    return answers


def all_openings():
    table = Counter()
    control = Counter()
    rows = {}
    for hands in product(range(3), repeat=6):
        old = model((0, *hands), False)
        a, b = modes(old)
        for leaf in range(3):
            new = model((0, *hands, leaf), True)
            u, v = modes(new)
            table[a, u] += 1
            control[b, v] += 1
            assert predict(a) == u
            assert rows.setdefault(old, u) == u
    assert table == EXPECTED
    assert control == {(7, 9): 1089, (11, 14): 962, (11, 9): 136}
    print("D lines", dict(table), "squared", dict(control))
    maps = []
    for squared, n in ((False, 27), (True, 39)):
        answers = prefix(rows, n, squared)
        possible = {}
        for head, k in answers.items():
            possible.setdefault(head[:-1], set()).add(k)
        witness = next(x for x, y in possible.items() if y == {18, 23})
        print(
            "Sufficient",
            n,
            "one fewer can give 18 or 23",
            "".join("0+-"[v] for v in witness),
        )
        maps.append(answers)
    return maps


def native(row, limit):
    (dest, slots), rot = R["normalize"](row)
    tapes = [bytes.fromhex(w) for w in row["free"]]
    R["R"]["settle"](
        row, (dest, slots), [3000] + [0] * (len(tapes) - 1), row["first"], 0, tapes
    )
    hands = tuple((x - y) % 3 for x, y in zip(row["first"], rot, strict=True))
    if row.get("start"):
        assert hands == tuple(map(int, row["start"][: len(tapes)]))
    who = [slots[1][j] for j in (0, 2, 6)]
    series = []
    for intake, group in groupby(tapes[1], lambda x: x >= 3):
        if intake:
            marks = list(group)
            assert len(marks) == len(set(marks)) and marks.count(who[0]) == 1
            series.append((marks.count(who[1]), marks.count(who[2])))
            if len(series) == limit:
                break
    assert len(series) == limit
    assert series[:256] == R["signals"](R["ports"](len(tapes) == 8), hands)
    return period(series, 40 if len(tapes) == 7 else 51), hands


def panel(path, limit, maps):
    raw = decompress(path.read_bytes())
    if limit == 960:
        assert (
            sha256(raw).hexdigest()
            == "4977dedcb3c214f45f6045630619d878058382d6bad297392d98011a29781186"
        )
    rows = json.loads(raw)
    signed = Counter()
    misses = []
    for x, y in zip(rows[::2], rows[1::2], strict=True):
        assert all(x.get(k) == y.get(k) for k in ("level", "priority", "seed", "start"))
        old, a = native(x, limit)
        new, b = native(y, limit)
        assert a == b[:-1]
        i, j = modes(old)
        m, n = modes(new)
        assert predict(i) == m
        assert maps[0][old[:27]] == maps[1][tuple(d * d for d in old[:39])] == m
        signed[i, m] += 1
        if predict(j) != n:
            assert (j, n) == (11, 9)
            misses.append((x["level"], x["seed"], x.get("start", "")))
        if x.get("start") == "00000110":
            assert (i, m) == (14, 18)
        if x.get("start") == "00000012":
            assert (i, m, j, n) == (7, 9, 11, 9)
    print(path.name, dict(signed), "squared misses", misses)
    if limit == 960:
        assert len(rows) == 32 and len(misses) == 6
    else:
        assert len(rows) == 64 and misses == [(202, 1482, "")] * 2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    maps = all_openings()
    panel(HERE.parent / "books.json.gz", 256, maps)
    panel(HERE / "free.json.gz", 960, maps)
