"""Compare full records of observer 19 with attainable single-tick probabilities."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import comb
from pathlib import Path
from runpy import run_path


def records():
    path = Path(__file__).resolve().parents[2] / "two_states/clock.py"
    return run_path(str(path))["books"]()


@cache
def c(n):
    return Q(n, n + 1) ** (n + 1)


@cache
def tick(d, n):
    assert 1 <= d < n
    return c(max(1, d // (n - d)))


@cache
def benchmark(d, D):
    """Try every loop length, with the first pass shortened as necessary."""
    assert d < D
    choices = []
    for k in range(1, d + 1):
        n = d // k
        z = (d - D) % k
        m = (D - d + z) // k
        assert n >= 1 and m >= 1 and d - z + m * k == D
        p = Q(n, n + m)
        value = comb(n + m - 1, m) * p**n * (1 - p) ** m
        choices.append((value, k, z, m))
    return max(choices)


def complexity(w):
    return next(j for j in range(1, len(w) + 1) if w[j:] in w[:-1])


def prefixes(d, times):
    # Each entry ending at t is (number of earlier bits, upper bound).
    options = {}
    for x, t in zip((0,) + times, times):
        if t - x > d:
            options.setdefault(t, []).append((x, tick(d, t - x)))
    i, j, k, b, e = times
    if d == 18:
        # The complexity-19 factor from BOOK.md, after the first tick.
        options.setdefault(b, []).append((i, c(18)))
    U = [Q(1)]
    for t in range(1, 101):
        best = U[-1]
        for x, cost in options.get(t, []):
            best = min(best, U[x] * cost)
        U.append(best)
    return U


def audit(d, D, times):
    U = prefixes(d, times)
    g = benchmark(d, D)[0]
    weights = Counter(g / u for u in U[:D])
    total = sum(count * q for q, count in weights.items())
    if U[-1] < g:
        return "product", 0
    if total > d:
        return "sum", 0
    # For each suffix, assign an integer charge smaller than K*g/U (strict
    # comparison) or at most K*g/U (weak). Each state can hold at most K-1.
    for strict in (True, False):
        for K in range(1, 21):
            charged = sum(
                count * ((K * q.numerator - int(strict)) // q.denominator)
                for q, count in weights.items()
            )
            if charged > d * (K - 1):
                return "strict" if strict else "weak", K
    return "open", 0


def check():
    books = records()
    assert len(books) == 14 and sum(books.values()) == 704
    first = Counter()
    extra = Counter()
    for w, n in sorted(books.items(), reverse=True):
        times = tuple(i for i, ch in enumerate(w, 1) if ch == "1")
        assert len(w) == 100 and len(times) == 5
        i, j, k, b, e = times
        assert 20 <= i <= 42 and (j, k) == (i + 1, i + 19)
        assert b - k in (4, 6, 8, 10, 12)
        assert complexity(w[i:b]) == 19
        D = complexity(w)
        assert 48 <= D <= 81
        assert all(
            not w[x:].startswith(w[y:]) for x in range(D) for y in range(x + 1, D)
        )
        marks = []
        for d in range(1, D):
            proof, K = audit(d, D, times)
            if d <= 18:
                assert proof in ("product", "sum", "strict")
                first[proof, K] += 1
            else:
                extra[proof, K] += 1
                if proof == "weak":
                    assert i > d
                    r = d // (i - d)
                    v = c(r)
                    g = benchmark(d, D)[0]
                    multiplicity = v / g
                    assert r in (2, 3) and multiplicity in (2, 3)
                    assert D - i > d * (multiplicity - 1)
                    assert d - 18 < r * (i - d)
                    assert i + 19 < D
                if proof != "open":
                    marks.append(str(d) + ("*" if proof == "weak" else ""))
        print(times, "settings", n, "D", D, "extra", ",".join(marks) or "-")
    assert first == {("product", 0): 158, ("sum", 0): 93, ("strict", 10): 1}
    assert sum(n for (name, _), n in extra.items() if name == "weak") == 22
    assert sum(extra.values()) == 657 and extra["open", 0] == 614
    print("Through 18", dict(first))
    print("Higher (* and weak need SATURATION.md)", dict(extra))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
