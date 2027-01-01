"""Test one clock comparison for both sponsor/relay pairs, using only matched issues."""

from collections import Counter
from itertools import accumulate
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "check.py"))
D = G["D"]
P = G["ARMS"] / "twins/exchange"
SIDES = ((0, 1), (7, 4))
LIMITS = (100, 200)


def menu():
    for label in (
        "visits/one",
        "visits/books",
        "visits/sales",
        "pulse",
        "split",
        "nine",
    ):
        raw = decompress((P / (label + ".json.gz")).read_bytes())
        if label == "visits/one":
            assert (
                sha256(raw).hexdigest()
                == "3ca0675c9e330f70d6e72447247088206da092379b8585283078a6ed1123def7"
            )
        for rec in json.loads(raw):
            pr, pair, h, first, *rest = rec
            words = rest[-3 if label == "visits/sales" else -2]
            yield label, pr, tuple(map(bytes.fromhex, words)), first
    yield from G["panel"]()
    yield from G["held"]()


def appointments(b, paid, pr, first):
    # Base dates at d=0. Only the working issue has a fixed place in a turn.
    fixed = {}
    for u, v in SIDES:
        origin = (
            12000
            if not u
            else 12000 - (3000 + 1000 * (2 * pr - 1)) + 6000 * (first == 19)
        )
        h = next(x for x in b[u] if x < 3)
        t = []
        num = 0
        for x in b[u]:
            if x < 3:
                assert x == (num + h) % 3
                val = origin + 6000 * (1 + num // 3) + (num % 3 - (2 - h)) * 250
                num += 1
            else:
                assert num % 3 == 0
                val = origin + 6000 * (num // 3) + 3000
            t.append(val)
        fixed[u] = t
        dates = [None] * len(b[v])
        f = {r: i for r, w, i in paid[v] if w == u}
        n = 0
        pos = 0
        for i, x in enumerate(b[v]):
            if i in f:
                n += 1
                assert t[f[i]] == origin + 6000 * n
                pos = 0
            if x < 3:
                if pos == 0:
                    before = (3 - x) % 3
                assert pos < 3 and x == (pos - before) % 3
                dates[i] = origin + 6000 * n + 3000 + 250 * (pos - before)
                pos += 1
        fixed[v] = dates
    return fixed


def extend(b, paid, fixed, limits=LIMITS):
    # Each issue has one unknown base date. A worker paying a relay uses
    # this date as is. All other matched issues shift by -d. A receipt
    # always uses its matched issue plus d. Check local order at both ends.
    off = list(accumulate(map(len, b), initial=0))
    slope = [0] * off[-1]
    for u, items in enumerate(paid):
        for _, v, s in items:
            slope[off[v] + s] = int(u in (1, 4)) - 1
    value = [0] * off[-1]
    pins = {}
    lines = []
    for u, book in enumerate(b):
        line = []
        delivered = iter(paid[u])
        for j, x in enumerate(book):
            if x < 3:
                k = off[u] + j
                shift = slope[k]
            else:
                r, v, i = next(delivered)
                assert r == j
                k = off[v] + i
                shift = slope[k] + 1
                assert shift == int(u in (1, 4))
            line.append((k, shift))
            if u in fixed and fixed[u][j] is not None:
                stamp = fixed[u][j]
                assert shift == -int(u in (1, 4))
                assert pins.setdefault(k, stamp) == stamp
                value[k] = stamp
        lines.append(line)
    edges = [[] for _ in value]
    degree = [0] * len(value)
    for line in lines:
        for (i, a), (j, z) in zip(line, line[1:]):
            weight = (a - z) * (limits[-1] if a >= z else limits[0]) + 1
            degree[j] += 1
            edges[i].append((j, weight))
    order = [i for i, k in enumerate(degree) if not k and edges[i]]
    for i in order:
        for j, weight in edges[i]:
            lower = value[i] + weight
            if lower > value[j]:
                assert j not in pins, (i, j, lower, value[j])
                value[j] = lower
            degree[j] -= 1
            if not degree[j]:
                order.append(j)
    assert not any(degree)
    for d in limits:
        dates = [[value[k] + a * d for k, a in line] for line in lines]
        for u, row in enumerate(dates):
            assert all(x < y for x, y in zip(row, row[1:]))
            assert all(row[r] - dates[v][s] == d for r, v, s in paid[u])
            if u in fixed:
                shift = d if u in (1, 4) else 0
                assert all(
                    x is None or x == y + shift
                    for x, y in zip(fixed[u], row, strict=True)
                )
    return lines, value


COUNTS = {
    "exchange": 3240,
    "visits/books": 520,
    "lattice": 512,
    "pulse": 360,
    "rotations": 360,
    "original": 282,
    "nine": 280,
    "echo": 240,
    "donated": 162,
    "visits/one": 160,
    "visits/sales": 160,
    "split": 80,
}


def check():
    counts = Counter()
    seen = set()
    for label, pr, b, first in menu():
        paid = D["routes"](pr, b)
        fixed = appointments(b, paid, pr, first)
        extend(b, paid, fixed)
        seen.add(b)
        counts[label] += 1
    assert counts == COUNTS and len(seen) == 5626
    print("Common dates", counts, len(seen))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
