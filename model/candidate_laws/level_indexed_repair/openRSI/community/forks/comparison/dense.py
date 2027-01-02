"""Reach both work tangents with unweighted closed cycles at volume 1/5."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product
from math import gcd, lcm
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "frames.py"))
C = R["C"]
CAP = run_path(str(HERE / "cap.py"))
PERIODS = {"F": (981, 1357, 6208), "A47": (384, 33370, 175)}
FINGERPRINT = {
    "F": (
        "dense.gz",
        "8e97ecc8eb68dee8e292577913676b52410da8b8dee52efb018dff037be8a1cc",
    ),
    "A47": (
        "a47.gz",
        "f4eea659b5ac7aed1d3ba0f4aa271c534253e50980c8856a37a0776a795e440a",
    ),
}
TRIALS = {"F": (13720945165, 794919477), "A47": (372311910, 18757929)}


def plan(name):
    if name == "A47":
        out = C["policy"]("A2")
        out[37] = [int(i < 5) for k in (18, 20) for _ in range(47) for i in range(k)]
        return out
    assert name == "F"
    return {
        u: [-(-a * j // b) + (-a * (j - 1) // b) for j in range(1, b + 1)]
        for u, a, b in [(1, 16, 54), (37, 1, 2), (7, 4440, 4882)]
    }


def design(p, n, u, v):
    assert n % 3 == 0 and gcd(v, 329) == 1
    P, m = 329 * v, 843 * v - 329 * u
    c = 3 * n * m - p * m - n * P - 5 * p * P
    h = n * m + 5 * p * m + 5 * n * P - 15 * p * P
    r0 = F(c, h)
    c, h = r0.numerator, r0.denominator
    assert gcd(n, m) == gcd(n * m, h) == 1
    j = 3 * p - n
    b = 8 * j // 3 - p
    e = 3 * b - j
    a = 3 * c - h
    assert min(a, b, e, j) > 0
    rates = (3 - F(b, e), 3 - F(v, u), 3 - F(c, a))
    assert all(0 <= g < 2 for g in rates)
    rs = (F(p, n), F(P, m), r0)
    x, y, z = (r / (1 - r) for r in rs)
    assert 4 * (x * y + x * z + y * z) == 3 + 2 * (x + y + z)
    return (n, m, h), rates, rs


def tangent(rs, idx):
    x, b, c = (r / (1 - r) for r in rs)
    e = x + b + c
    f = x * b + x * c + b * c
    d = 3 + 2 * e + f
    assert f / d == F(1, 5)
    q = 1 + 2 * f / d - 3 / d
    assert q == CAP["A"]["Q"][idx]
    # Along the circle, half the derivative of log(Q_minus-Q_plus).
    a = 1 + e + f + b
    drift = (x - c) / b + (c - b) / (1 + x) + (b - x) / (1 + c) - 2 * (x - c) / a
    assert drift != 0 and 4 * (b - c) / (4 * (x + b) - 2) != 0
    slope = CAP["area"](q, 1 + q - F(1, 5))[1]
    gain = CAP["ratio"](CAP["L"], slope)
    CAP["digit_check"](
        "A" if idx == 0 else "D", gain, 15472549203 if idx == 0 else 15472257427, 11
    )
    return gain


def count(words, extra):
    # Partition by residues common to the three periods before multiplying.
    a, b, c = map(len, words)
    s = lcm(gcd(a, b), gcd(a, c), gcd(b, c))
    steps = [gcd(s, h) for h in (a, b, c)]
    assert s * (a // steps[0]) * (b // steps[1]) * (c // steps[2]) == lcm(a, b, c)
    seq = (words[0], extra, words[2])
    rows = Counter()
    for j, h in enumerate(C["ARMS"]):
        for t in range(s):
            counts = [
                Counter(line[(t - int(i > j)) % stride :: stride])
                for i, (line, stride) in enumerate(zip(seq, steps, strict=True))
            ]
            for i, (k, u, v), last_bit in product(*counts):
                if (i, k == 33, last_bit)[j]:
                    continue
                rows[h, k, i, last_bit, int(u), int(v)] += (
                    counts[0][i] * counts[1][k, u, v] * counts[2][last_bit]
                )
    return rows


def replay(name, native):
    periods = PERIODS[name]
    if name == "F":
        ns, rates, rs = design(383, 981, 1, 2)
        assert ns == periods
        targets = (rs[0], rs[2], F(144, 329), F(1, 2))
    else:
        rates = C["A"]["RATES"][0]
        targets = (F(25, 64), F(17, 35), F(144, 329), F(19, 47))
    file, digest = FINGERPRINT[name]
    data = decompress((HERE / file).read_bytes())
    assert sha256(data).hexdigest() == digest
    if native:
        assert C["acquire"]([name], [periods], plan) == data
    both = []
    for (books, peers, first, _), [record] in zip(
        C["SRC"]["captures"](), json.loads(data), strict=True
    ):
        start = {
            u: (first[u] + sum(w.count(i) for i in range(3))) % 3
            for u, w in books.items()
        }
        words = C["read"](name, periods, start, peers, record, plan, rates)
        extra, back = R["second"](peers, record, start, words[1])
        assert len(back[35]) == len(back[37]) == sum(words[1])
        for u, s in [(35, 329), (37, 2 if name == "F" else 2209)]:
            assert back[u] == back[u][:s] * (len(back[u]) // s) and not back[u][-1]
        measured = tuple(
            F(sum(w), len(w)) for w in (words[0], words[2], back[35], back[37])
        )
        assert measured == targets
        if name == "A47":
            assert {sum(back[37][i:2209:47]) for i in range(47)} == {19}
            assert {sum(words[0][i::2]) for i in range(2)} == {75}
            assert {sum(words[2][i::5]) for i in range(5)} == {17}
        rows = count(words, extra)
        n = sum(rows.values())
        assert n == lcm(*periods) * sum(1 - F(sum(w), len(w)) for w in words)
        law = {k: F(t, n) for k, t in rows.items()}
        assert len(law) == 48 and law == R["lists"](targets)
        both.append(law)
    assert len(both) == 2 and both[0] == both[1]
    G = R["model"](targets)
    paths = {k: R["path"](k) for k in law}
    for i, j in product(range(5), repeat=2):
        assert sum(p * paths[k][i][j] for k, p in law.items()) == G[i][j]
    marks = {k: sum(1 << j for j in range(5) if a[j][j]) for k, a in paths.items()}
    counts = {}
    for z in range(1, 32):
        ids = [j for j in range(5) if z & (1 << j)]
        counts[z] = sum(p for k, p in law.items() if marks[k] & z == z)
        assert counts[z] == R["det"](R["sub"](G, ids, ids))
    assert counts[7] == F(1, 5)
    assert (n, n * counts[31]) == TRIALS[name]
    print(
        name,
        n,
        "trials by recurrence, 48 reports, 31 minors, all five",
        int(n * counts[31]),
    )
    return law, G, counts


def check_a(native=False):
    return replay("A47", native)


def check(native=False):
    return replay("F", native)


def verify(native=False):
    check(native)
    check_a(native)
    ga = tangent((F(25, 64), F(329, 710), F(17, 35)), 0)
    gd = tangent((F(16, 41), F(329, 703), F(13, 27)), 3)
    assert gd[1] < ga[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify("--acquire" in sys.argv)
