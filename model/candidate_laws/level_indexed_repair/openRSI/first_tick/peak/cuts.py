"""Suffix cuts for the full receipt records of observer 19."""

from collections import Counter
from pathlib import Path
from runpy import run_path

BASE = run_path(str(Path(__file__).with_name("records.py")))


def clash(x, y):
    return not (x.startswith(y) or y.startswith(x))


def width(words):
    # Retain the maximal elements for the prefix order.
    v = sorted(set(words))
    return sum(not y.startswith(x) for x, y in zip(v, v[1:] + [""]))


def blocks(w, D):
    for a in range(D):
        b = a + 1
        while b < D and w[b] == w[a]:
            b += 1
        if b < D:
            yield a, b + 1


def options(w, D):
    """For every location of the half-probability cut, record (a,b,blocked)."""
    suffix = [w[j:] for j in range(D)]
    rules = [[] for _ in range(D + 1)]
    for a, b in blocks(w, D):
        late = [
            j for j in range(b, D) if all(clash(w[h:j], suffix[j]) for h in range(a, b))
        ]
        # Longest prefix at j still compatible with some tested suffix.
        longest = []
        for j in range(a):
            k = 0
            while j + k < a and any(
                not clash(x, w[j : j + k + 1]) for x in suffix[a:b]
            ):
                k += 1
            longest.append(k)
        for t in range(D + 1):
            r = min(a, max(0, t - 1))
            selected = [w[j:r] for j in range(r) if r - j > longest[j]]
            certain_count = width(selected) + D - b
            selected.extend(suffix[j] for j in late if j >= t)
            count = width(selected)
            rules[t].append((a, b, count, certain_count))
    return rules


def compare(d, D, rules):
    # The late tick benchmark is exact for D <= 2d.
    assert d < D <= 2 * d
    r = d // (D - d)
    weak = False
    for t, row in enumerate(rules):
        result = 0
        for a, b, blocked, certain in row:
            n = b - a
            k = d - blocked
            if k >= n:
                continue
            if k <= 0 or a >= t or b < t:
                result = 2
                break
            s = max(1, k // (n - k))
            if s < r:
                result = 2
                break
            if s == r:
                # Equality would force M_b=1. Now all later suffix owners
                # exclude every earlier suffix, without the prefix test.
                assert certain >= blocked
                j = d - certain
                if j <= 0 or j < r * (n - j):
                    result = 2
                    break
                result = 1
        if result == 0:
            return "open"
        if result == 1:
            weak = True
    return "weak" if weak or r == 1 else "strict"


def controls():
    assert clash("110", "100") and not clash("11", "110")
    assert width(["0", "00", "01", "1", "10", "110", "11", "11"]) == 4
    # Genuine one-tick words attain the benchmark in this entire band.
    # A proof of strictness for any of them would be an error.
    for D in range(3, 16):
        for bit in "01":
            target = bit * (D - 1) + str(1 - int(bit))
            rules = options(target, D)
            for d in range((D + 1) // 2, D):
                assert compare(d, D, rules) != "strict"


def check():
    controls()
    counts = Counter()
    for w in sorted(BASE["records"](), reverse=True):
        D = BASE["complexity"](w)
        times = tuple(j for j, ch in enumerate(w, 1) if ch == "1")
        rules = options(w, D)
        result = {"strict": [], "weak": [], "open": []}
        for d in range(19, D):
            if BASE["audit"](d, D, times)[0] != "open":
                continue
            mark = compare(d, D, rules) if D <= 2 * d else "open"
            counts[mark] += 1
            result[mark].append(d)
        print(times, D, result["strict"], result["weak"], flush=True)
    assert counts == {"strict": 151, "weak": 156, "open": 307}
    print(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
