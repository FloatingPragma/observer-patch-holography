"""Recover 48 directed frequencies from four rates and eight unsigned counts."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "crossed.py"))
T, R = C["T"], C["R"]
D = T["D"]
ROWS = tuple(C["REF"])
FLAGS = {r: sum(v << i for i, v in enumerate(T["marks"](R["path"](r)))) for r in ROWS}
LEFT, RIGHT = (1, 4), (8, 16)
PAIRS = tuple(a + b for a, b in product(LEFT, RIGHT))
SELECTED = (*LEFT, *RIGHT, *PAIRS)


def measure(law, tests=SELECTED):
    return {m: sum(p for r, p in law.items() if FLAGS[r] & m == m) for m in tests}


def basis(rates):
    # Each pair has one free correlation once both Bernoulli rates are given.
    a, b, c, d = rates

    def prob(i, x):
        return x if i else 1 - x

    out = {m: {} for m in (0, *SELECTED)}
    for r in ROWS:
        h, k, i, j, u, v = r
        left_mass = prob(i, a) * prob(j, b)
        w = prob(u, c) * prob(v, d)
        x = (-1) ** (i + j)
        y = (-1) ** (u + v)
        left = 1 if h == 0 else 4
        right = 16 if k == 35 else 8
        out[0][r] = left_mass * w
        for m in LEFT:
            out[m][r] = x * w if m == left else 0
        for m in RIGHT:
            out[m][r] = y * left_mass if m == right else 0
        for m in PAIRS:
            out[m][r] = x * y if m == left + right else 0
    return out


def pivots(rates):
    a, b, c, d = rates
    L = 3 - a - b
    R = 3 - c - d
    return {0: L * R - 1, 1: -R, 4: -R, 8: -L, 16: -L, **{m: 1 for m in PAIRS}}


def structure():
    # Multiaffine entries are fixed by their values on the 16 corners.
    for rates in product((0, 1), repeat=4):
        columns = basis(rates)
        for m, p in pivots(rates).items():
            measured = measure(columns[m], (0, *SELECTED))
            tests = (0, *SELECTED) if m in PAIRS else (0, *LEFT, *RIGHT) if m else (0,)
            for k in tests:
                assert measured[k] == (p if k == m else 0)
            # Both payer balances are linear, even on signed directions.
            left, right, neither = balance(columns[m])
            assert left == right == neither


def balance(law):
    totals = [0, 0, 0]
    for (h, k, i, j, u, v), w in law.items():
        if h == 38:
            totals[0] += w * (2 - i - j)
        elif k == 33:
            totals[1] += w * (2 - u - v)
        else:
            totals[2] += w
    return totals


def recover(rates, observed):
    assert all(0 <= v < 1 for v in rates) and set(observed) == set(SELECTED)
    out = dict.fromkeys(ROWS, F(0))
    target = {0: F(1), **observed}
    for m, col in basis(rates).items():
        residual = target[m] - measure(out, [m])[m]
        gain = F(residual, pivots(rates)[m])
        for r in ROWS:
            out[r] += gain * col[r]
    assert measure(out) == observed and sum(out.values()) == 1
    return out


def compare(rates, law):
    predicted = recover(rates, measure(law))
    assert predicted == law
    return predicted


def direct(words, extra):
    """Independent enumeration by 33's three issues. Stale answers carry over."""
    from collections import Counter
    from math import lcm

    left, middle, right = words
    assert tuple(R["C"]["ARMS"]) == (96, 38, 0)
    counts = Counter()
    k, u, v = extra[-1]
    j = right[-1]
    for t in range(lcm(len(left), len(middle), len(right))):
        i = left[t % len(left)]
        if not i:
            counts[96, k, i, j, int(u), int(v)] += 1
        k, u, v = extra[t % len(middle)]
        if k != 33:
            counts[38, k, i, j, int(u), int(v)] += 1
        j = right[t % len(right)]
        if not j:
            counts[0, k, i, j, int(u), int(v)] += 1
    return counts


def missed(law, counts, words, extra, rates, forecast):
    # Same local rates. The signed path table and schedule labels are withheld.
    n = sum(counts.values())
    guess = recover(rates, measure(law))
    wrong = sum(law[r] != guess[r] for r in ROWS)
    m = measure(law, range(1, 32))
    g = measure(guess, range(1, 32))
    a, b, c = balance(counts)
    absent, ab, cd = forecast
    assert absent == c and m[2] == 1 - F(absent, n)
    assert (sum(ab), sum(cd)) == (a - c, b - c)
    assert min(guess.values()) >= 0
    if wrong:
        assert wrong == 48 and {k for k in m if m[k] != g[k]} == set(m) - set(SELECTED)
        assert (a, b, c) == (287974, 287707, 287297)
        assert (ab, cd) == ((-91, 768), (-70, 480))
        assert m[2] == F(504856, 792153) and g[2] == F(186837, 293390)
        assert direct(words, extra) == counts
    else:
        assert a == b == c and m == g
    return wrong


def port_balance(words, extra):
    from math import gcd, lcm

    L = [1 - i for i in words[0]]
    R0 = [1 - i for i in words[2]]
    Z = [1 - i for i in words[1]]
    G = [(k == 33) * (2 - u - v) for k, u, v in extra]
    assert [int(k != 33) for k, _, _ in extra] == Z
    assert sum(G) == sum(Z)
    span = lcm(len(L), len(Z), len(R0))

    def pair(A, B, d=0):
        a, b = len(A), len(B)
        g = gcd(a, b)
        return (
            span
            // lcm(a, b)
            * sum(sum(A[t::g]) * sum(B[(t + d) % g :: g]) for t in range(g))
        )

    return (
        pair(L, Z, -1) + pair(R0, Z),
        (pair(L, Z) - pair(L, Z, -1), pair(R0, Z, 1) - pair(R0, Z)),
        (pair(L, G, -1) - pair(L, Z, -1), pair(R0, G) - pair(R0, Z)),
    )


def purchases():
    from gzip import decompress
    from hashlib import sha256
    import json

    calls = R["C"]
    old = decompress((HERE / "calls.gz").read_bytes())
    assert sha256(old).hexdigest() == calls["DIGEST"]
    for (books, peers, first, _), raws in zip(
        calls["SRC"]["captures"](), json.loads(old), strict=True
    ):
        start = {
            u: (first[u] + sum(w.count(j) for j in range(3))) % 3
            for u, w in books.items()
        }
        result = {}
        for name, periods, raw in zip(
            calls["NAMES"], calls["PERIODS"], raws, strict=True
        ):
            words = calls["read"](name, periods, start, peers, raw)
            extra, back = R["second"](peers, raw, start, words[1])
            rates = tuple(
                F(sum(w), len(w)) for w in (words[0], words[2], back[35], back[37])
            )
            forecast = port_balance(words, extra)
            counts = D["count"](words, extra)
            n = sum(counts.values())
            law = {r: F(w, n) for r, w in counts.items()}
            assert set(law) == set(ROWS)
            wrong = missed(law, counts, words, extra, rates, forecast)
            assert bool(wrong) == (name == "A")
            result[name] = rates, counts
        assert result["A"][0] == result["A2"][0]
        assert balance(result["A2"][1]) == [2876931] * 3
        yield result


def check(existing=None):
    structure()
    rates = tuple(C["RATES"])
    first, second = C["records"](False)
    assert first == second
    vectors = []
    for raw in first.values():
        assert sum(raw.values()) == C["N"]
        p = compare(rates, {r: F(w, C["N"]) for r, w in raw.items()})
        vectors.append([1, *measure(p).values()])
    # A full-dimensional convex family. No single selected entry can be dropped.
    for i in range(9):
        j = next(j for j in range(i, len(vectors)) if vectors[j][i])
        vectors[i], vectors[j] = vectors[j], vectors[i]
        for j in range(i + 1, len(vectors)):
            factor = F(vectors[j][i], vectors[i][i])
            vectors[j] = [
                a - factor * b for a, b in zip(vectors[j], vectors[i], strict=True)
            ]
    print("12 schedules, 48 directed cells each, nine independent columns")
    a, b = purchases()
    assert a == b
    cases = (
        existing
        if existing is not None
        else R["check"]() + (D["check"](), D["check_a"]())
    )
    others = [
        (*rates[:3], F(1, 2)),
        rates,
        rates,
        (F(383, 981), F(2883, 6208), F(144, 329), F(1, 2)),
        (F(25, 64), F(17, 35), F(144, 329), F(19, 47)),
    ]
    for name, (law, _, counted), rs in zip(
        ("D1", "D2", "D47", "F", "A47"), cases, others, strict=True
    ):
        predicted = compare(rs, law)
        assert measure(predicted, range(1, 32)) == counted
        # No last door, sharing flag, or all-five input to the recovered table.
        T["score"](name, (predicted, None, counted))
        print(name, "all five", counted[31])
        if name == "D2":
            assert counted[31] == F(66977, 1292065)
    # A legal reweighting outside the span can change direction without
    # changing any unsigned mark. This is a mathematical control.
    u, v = (96, 33, 0, 1, 1, 0), (38, 35, 1, 1, 0, 0)
    ref = dict(C["REF"])
    alt = ref.copy()
    moved = alt[u] / 2
    alt[u] -= moved
    alt[v] += moved
    assert FLAGS[u] == FLAGS[v] and measure(ref, range(32)) == measure(alt, range(32))
    assert recover(rates, measure(alt)) == ref != alt


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
