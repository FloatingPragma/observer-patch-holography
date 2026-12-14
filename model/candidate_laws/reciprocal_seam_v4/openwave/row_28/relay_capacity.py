"""Fixed binary launches on a Level 202 path, erased holder 3 at count three."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import factorial
from pathlib import Path

from . import census

OUT = Path(__file__).with_suffix(".json")
GUIDE = "03da570cecff0870e8c4b8ed02ee70b4f415cac409acfd4016a63592fd3b1ac3"
CODE = (0b000000, 0b000100, 0b011011, 0b011111, 0b100100, 0b111110)
HIT = (0b00000, 0b00100, 0b01001, 0b10111, 0b11010, 0b11111)
HALF = (27, 9, 10, 10, 9, 4, 3, 6, 9, 4, 3, 6, 3, 5, 3, 12)
WEIGHTS = HALF + HALF[::-1]


def chart():
    base = census.shared()
    raw = (census.ROOT.parent.parent / "guide.json").read_bytes()
    assert sha256(raw).hexdigest() == GUIDE
    guide = json.loads(raw)
    assert guide["manifest_sha256"] == base["manifest"]
    p, sites = guide["priorities"], guide["source_offsets"]
    assert len(set(sites)) == len(sites) == len(p) + 1 == 2049
    windows = [
        i for i in range(len(p) - 4) if p[i] > p[i + 1] < p[i + 2] > p[i + 3] < p[i + 4]
    ]
    picked = []
    for i in windows:
        if not picked or i >= picked[-1] + 6:
            picked.append(i)
    j = picked[0]
    return dict(
        primary=base,
        guide=GUIDE,
        windows=len(windows),
        starts=picked,
        first_offsets=sites[j : j + 6],
        priorities=p[j : j + 5],
    )


def exchange(x, j):
    d = ((x >> (4 - j)) ^ (x >> (5 - j))) & 1
    return x ^ ((3 * d) << (4 - j))


def channel(x):
    # Gaussian integers over (1+i)^7. A B A is palindromic up to disjoint gates.
    a = [(int(v == x), 0) for v in range(64)]
    for j in (1, 3, 0, 2, 4, 1, 3):
        b = []
        for v, (r, s) in enumerate(a):
            u, w = a[exchange(v, j)]
            b.append((r - w, s + u))
        a = b
    counts = [0] * 32
    for v, (r, s) in enumerate(a):
        counts[(v >> 3) * 4 + v % 4] += r * r + s * s
    assert sum(counts) == 128
    return counts


def read():
    data = chart()
    rows = [channel(x) for x in range(64)]
    assert all(any(row[y] for y in HIT) for row in rows)
    assert all(sum(rows[x][j] > 0 for x in CODE) <= 1 for j in range(32))
    k = max(
        sum(F(n * n * sum(WEIGHTS), 128**2 * q) for n, q in zip(row, WEIGHTS))
        for row in rows
    )
    target = 6 * census.PIXEL / 4
    assert k < 11 * F(19, 20) ** 2
    assert census.CELLS % 6 == 2 and F(23, 22) ** 32 > 4
    partial = sum(target**j / factorial(j) for j in range(12))
    assert (
        F(23, 2) < partial
        and partial + target**12 / factorial(12) / (1 - target / 13) < 12
    )
    return dict(
        **data,
        code=[f"{x:06b}" for x in CODE],
        hitting=[f"{y:05b}" for y in HIT],
        comparison_weights=list(WEIGHTS),
        second_moment=str(k),
        target_nats=str(target),
        codewords=str(len(CODE) ** len(data["starts"])),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
