"""Read the signed words without grant labels and certify the real cost bounds."""

from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ENCLOSED = run_path(str(HERE.parent / "phase_marks/enclosed.py"))
TRIPLE = ENCLOSED["T"]
CYCLES = "e28c0ed162301200042b44fa5514c11dd88c4a62b44c1279f4c6e2832779f3fc"
CUTS = (1, 4, 7, 10, 12)
KAPPA = Q(73, 100)
ERROR = Q(3, 1000)


def changes(bits):
    """Use n real starts on the two turns. No wrap at the left edge."""
    n = len(bits) // 2
    assert bits[:n] == bits[n:] and sum(bits[:n]) == 1
    for gap in range(1, n):
        assert sum(bits[i] != bits[i + gap] for i in range(n)) == 2
    return n


def records():
    cases = TRIPLE["load"](HERE / "cycles.json.gz", CYCLES)
    assert [k for k, _, _ in cases] == [
        [p, 0, 0, c, 113, 118] for p in (False, True) for c in (0, 1)
    ]
    sizes = {}
    for key, _, paired in cases:
        # Discard every admission boundary before identifying the hits.
        raw = ["".join(col) for col in zip(*paired, strict=True)]
        w = TRIPLE["decode"](key, raw)
        for u, seq in w.items():
            assert len(seq) % 2 == 0 and seq == seq[: len(seq) // 2] * 2
            assert all(seq.count(-v) == w[v].count(u) for v in w)
        book = w[10]
        issues = [i for i, x in enumerate(book, 1) if x < 0]
        assert len(book) == 116 and len(issues) == 78
        hits = [False] + [(a, b) == (3, -3) for a, b in zip(book, book[1:])]
        if key[3]:
            assert not any(hits)
            continue
        paid = [hits[i - 1] for i in issues]
        assert [i for i, b in enumerate(hits, 1) if b] == [10, 68]
        assert [i for i, b in enumerate(paid, 1) if b] == [7, 46]
        assert (changes(paid), changes(hits)) == (39, 58)
        assert w[40] == (23, -23, 23, -42, 23, -42) * 4
        spans = [
            ENCLOSED["window"](w, (40, 23, 10), a, b)
            for a, b in zip(CUTS[:-1], CUTS[1:], strict=True)
        ]
        assert spans == [(5, 33), (36, 60), (63, 91), (94, 109)]
        for n, dates in ((39, issues), (58, range(1, len(book) + 1))):
            counts = [sum(a <= i <= b for i in dates) for a, b in spans]
            assert sizes.setdefault(n, counts) == counts
    assert sizes == {39: [20, 17, 20, 11], 58: [29, 25, 29, 16]}
    return sizes


def witness(n, levels):
    """One unordered transition for every residue up to sign."""
    d = len(levels)
    assert (d - 1) * (d - 2) < n - 1 <= d * (d - 1)
    edges = {}
    for i, x in enumerate(levels):
        for y in levels[:i]:
            k = (x - y) % n
            edges.setdefault(min(k, n - k), (x, y))
    assert set(edges) == set(range(1, n // 2 + 1))
    mass = [Q(0)] * n
    for x, y in edges.values():
        k = (x - y) % n
        weight = Q(1, n**2 * (2 if 2 * k == n else 1))
        mass[k] += weight
        mass[-k] += weight
    assert mass == [0] + [Q(1, n**2)] * (n - 1)
    assert 4 * d * sum(mass) < 1  # squared diameter bound


def cost(n, d, m, error):
    r = max(0, m - 2 * d + 1)
    square = r * (m - r) * (m - 1)
    scale = 10**7
    root = Q(isqrt(square * scale**2) + 1, scale)
    assert (root - Q(1, scale)) ** 2 <= square < root**2
    return 4 * max(0, r - error * root) / (n * KAPPA * (2 * (m // 2)))


def check():
    x = Q(232, 100)
    # Alternating lower bound on sin(x) and sign at the local minimum.
    assert (
        sum((-1) ** j * x ** (2 * j + 1) / factorial(2 * j + 1) for j in range(6))
        > KAPPA
    )
    assert KAPPA * x > 1 and (KAPPA * x - 1) ** 2 > 1 - KAPPA**2
    sizes = records()
    witness(39, [0, 1, 2, 4, 13, 18, 33])
    witness(58, [0, 1, 2, 3, 7, 21, 33, 37, 50])
    for n, d, exact, noisy in (
        (39, 7, "38.44", "37.71"),
        (39, 10, "4.04", "3.81"),
        (58, 9, "32.39", "31.75"),
    ):
        for error, floor in ((0, exact), (ERROR, noisy)):
            total = 288 * sum(cost(n, d, m, error) for m in sizes[n])
            assert Q(floor) < total < Q(floor) + Q(1, 100)
            assert not any(cost(n, n, m, error) for m in sizes[n])
            print(n, "positions", sizes[n], "d", d, "error", error, "bound >", floor)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
