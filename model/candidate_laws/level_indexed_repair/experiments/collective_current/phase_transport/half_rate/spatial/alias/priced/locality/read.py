"""Check what the 8 first/opposite launches allow a passive local sign to say."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt
from pathlib import Path
from runpy import run_path

BASE = Path(__file__).resolve().parents[2]
TRIAL = BASE / "capital/extended/forecast/transfer"
T = run_path(str(TRIAL / "tempo/read.py"))
JOBS = run_path(str(TRIAL / "balance/ten/read.py"))
Q = JOBS["Q"]


def dated(books, chart, model):
    start, passage, together, _ = model
    send, got, groups, _ = T["A"]["ledger"](chart, books, set(chart), 45)
    witness, graph, bursts = (defaultdict(list) for _ in range(3))
    for (x, y, _), (i, j) in T["A"]["matched"](send, got).items():
        a, b = (x, i), (y, j)
        witness[a].append((b, 0, 1, 1))
        witness[b].append((a, 0, 1, -1))
        bursts[a].append(b)
        if passage(x, groups[a], y):
            graph[a].append((b, 1))
            graph[b].append((a, -1))
    assert T["Q"]["ordered"](({0: 0, 1: 1}, {}, witness, []), {}) == []
    for (x, _), receipts in bursts.items():
        for a, b in combinations(receipts, 2):
            if together(x, a[0], b[0]):
                graph[a].append((b, 0))
                graph[b].append((a, 0))
    return groups, T["walk"](graph, start)


def records():
    jobs, raw = JOBS["check"](), Q["load"]()
    _, readers, rings, chart, _ = Q["LAB"]["layout"](202)
    blank, _ = Q["validate_release"](chart, rings, "---", raw["202/0"]["---"])
    model = T["calibrate"](chart, readers, blank)
    pages, words, total = {}, {}, 0
    for scan, letters in product((0, 1), product("fo", repeat=3)):
        key = "".join(letters)
        books, _ = Q["validate_release"](chart, rings, key, raw[f"202/{scan}"][key])
        groups, dates = dated(books, chart, model)
        long, short, _ = map(sum, zip(*jobs[key], strict=True))
        h = 3 + 2 * sum(x != key[1] for x in key[::2])
        assert h == 3 + 2 * (long - 66) == 3 + 2 * (short - 8)
        for a, (u, c, p, s) in zip(key, readers, strict=True):
            assert pages.setdefault((scan, u, a), books[u]) == books[u]
            bits = ""
            for j in range(45):
                mark = u, j + 1
                pay = groups[mark]
                if dates.get(mark) != 2 * j or set(pay) - {c} != {(p, s)[j % 2]}:
                    break
                bits += str(int(c in pay))
            assert words.setdefault((u, a), bits) == bits
            total += len(bits)
    assert len(pages) == 12 and total == 1728
    periods = {}
    for k, word in sorted(words.items()):
        miss = next(i + 1 for i, x in enumerate(word) if x != word[i % 4])
        period = next(i for i in range(1, len(word) + 1) if word[:-i] == word[i:])
        periods[k] = period
        print(*k, "length, first mismatch, minimum period", len(word), miss, period)
    assert min(periods.values()) == 28
    assert all(periods[64128, a] >= 42 for a in "fo")
    return words


def bound(p):
    c = [F(comb(2*j, j), 4**j) for j in range(p)]
    y = sum(c[j] * (c[j] - c[j+1]) for j in range(p - 1))
    z = y - F(1, p) - F(1, 2)
    assert z > 0 and 2*z*z > F(237, 10000)
    print("Lower bound on agreement", float(2*z*z))


def witnesses(words):
    # A 64-place Fourier clock. Lift the middle quarter by four units.
    lifted = [j + 64 * (24 <= j < 40) for j in range(64)]
    assert [v % 64 for v in lifted] == list(range(64))
    assert sum(F(v, 16) for v in lifted) / 64 + F(1, 32) == 3
    # Compare the first half step using a primitive 128th root.
    # For position k expand |sum_j exp(i*pi*(2k-1)*lifted[j]/64)|^2.
    # Group conjugates and bound cos(m*pi/64) via exact interval bisection.
    def cosine(k):
        k %= 128
        if k > 64:
            k = 128 - k
        if k in (0, 32, 64):
            return (1 - k//32,) * 2
        if k > 32:
            a, b = cosine(64-k)
            return -b, -a
        a, b = cosine(2*k)
        scale = 10**12
        return (F(isqrt(int((1+a)*scale**2/2)), scale),
                F(isqrt(int((1+b)*scale**2/2))+1, scale))

    # The 128-place witness has occupied mean 4 - (1+cot(pi/128))/32.
    # Bound cot(x) > (1-x^2/2)/x for 0<x<=22/896.
    x = F(22, 896)
    assert (1-x*x/2)/x > 31
    for pos, word in sorted(words.items()):
        same = {k for k, bit in enumerate(word) if bit == word[0]}
        pairs = {i for k in same for i in (2*k, 2*k+1)}
        for k, bit in enumerate(word):
            assert all((i in pairs) == (bit == word[0]) for i in (2*k, 2*k+1))
        assert {1, 2} <= pairs
        if pos[0] != 65180:
            continue
        coeff = Counter(((2*k-1)*(i-j)) % 128
                        for k in same for i in lifted for j in lifted)
        p, q = [sum(n*cosine(k)[i] for k, n in coeff.items()) / 4096 for i in (0, 1)]
        print(pos, "lifted", float(p), float(q), "mixed", float((127*q+1)/128))
        assert F(95, 1000) < p < q < F(98, 1000)


        # Coefficients of exp(-i h pi t/T), in Z[z]/(z^64+1), z=exp(i pi/64).
        # Use common denominator 2*128^2. The small admixture keeps all lines.
        for h in (3, 5, 7):
            lo, hi = [0] * 64, [0] * 64
            n = 16 * h

            def term(row, power, weight=1):
                row[power % 64] += (-weight if power % 128 >= 64 else weight)

            for j in range(n, 128):
                if j in lifted and j - n in lifted:
                    for k in same:
                        term(lo, 2*k*n, 8)
                for i in pairs:
                    for a, b in product((0, 1), repeat=2):
                        term(hi, i*n + a*(32-j) + b*(j-n-32))
            assert any(hi) and any(127*v+w for v, w in zip(lo, hi))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = records()
    bound(42)
    witnesses(data)
