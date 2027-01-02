"""State costs after a prefix. Exact replay on all observer-19 receipt words."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
from runpy import run_path

HIGH = run_path(str(Path(__file__).with_name("high.py")))
CUT = HIGH["CUT"]
BASE = HIGH["BASE"]


@cache
def lists(v, n):
    # n pairwise incompatible suffixes, starting at offsets 0,...,n-1.
    assert n <= BASE["complexity"](v)
    return CUT["options"](v, n), HIGH["screen"](v, n)


def excludes(v, n, d, price):
    """Exclude M(v) >= price. Uses only hypotheses on the remainder."""
    if d >= n or price <= Q(1, 4):
        return None
    first, second = lists(v, n)

    def impossible(t, a, b, used, certain):
        k = d - used
        if k >= b - a:
            return False
        if k <= 0 or a >= t or b < t:
            return True
        return BASE["tick"](k, b - a) < price

    if all(any(impossible(t, *x) for x in row) for t, row in enumerate(first)):
        return "half"
    if price <= Q(1, 3):
        return None

    def stronger(length, used, small):
        k = d - used
        if length == 0:
            return k < 0
        if k >= length:
            return False
        return k <= 0 or small or BASE["tick"](k, length) < price

    if all(any(stronger(*x) for x in row) for row in second):
        return "high"
    return None


def controls():
    # A true single-tick clock realizes the benchmark throughout this band.
    for n in range(3, 17):
        for d in range((n + 1) // 2, n):
            for a, b in ("01", "10"):
                assert not excludes(a * (n - 1) + b, n, d, BASE["tick"](d, n))


def check():
    controls()
    totals = Counter()
    for w in sorted(BASE["records"](), reverse=True):
        D = BASE["complexity"](w)
        times = tuple(i for i, bit in enumerate(w, 1) if bit == "1")
        i, a, b, c, e = times
        assert a == i + 1 and b == i + 19 and w[i + 1] == "0"
        proved = []
        for d in range(19, min(i + 1, (D + 1) // 2)):
            if BASE["audit"](d, D, times)[0] != "open":
                continue
            if d == i:
                j, prefix = i + 2, BASE["c"](d - 1)
            else:
                j, prefix = i, BASE["tick"](d, i)
            price = BASE["benchmark"](d, D)[0] / prefix
            method = excludes(w[j:], D - j, d, price)
            if method:
                totals[method] += 1
                totals["longer prefix"] += int(d == i)
                proved.append(d)
        print(times, D, proved)
    assert totals == {"half": 57, "high": 3, "longer prefix": 6}
    print(totals)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
