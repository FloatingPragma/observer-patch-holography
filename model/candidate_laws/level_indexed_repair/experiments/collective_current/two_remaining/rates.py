"""Test constant relative clock rates using only the two delivered mark sequences."""

from bisect import bisect_left
from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent


def readings():
    for name in ("stamps", "stamps_controls"):
        path = HERE / (name + ".json.gz")
        for reverse, i, j, front, _ in json.loads(gzip.decompress(path.read_bytes())):
            yield (name, reverse, i, j), front["123592"], front["123599"]


def brackets(a, b):
    """For each A receipt, last B in its past and first B in its future."""
    assert len(a) >= 90 and len(b) >= 103
    assert a == sorted(a) and b == sorted(b)
    result = {}
    for i, past in enumerate(a[:90], 1):
        future = bisect_left(b, i) + 1
        assert 0 <= past < future <= len(b)
        result[i] = past, future
    return result


def error_limit(bounds):
    """Eliminate phase and rate for a positive minimum error in B periods."""
    span = len(bounds)
    lower, upper = {}, {}
    for d in range(1, span):
        pairs = [(bounds[i], bounds[i+d]) for i in range(1, span+1-d)]
        # A zero mark supplies no lower bound or shared origin.
        lower[d] = max(right[0] - left[1] for left, right in pairs if right[0])
        finite = [right[1] - left[0] for left, right in pairs if left[0]]
        if finite:
            upper[d] = min(finite)
    limit, p, q = max(
        (Fraction(q*l - p*u, 2*(p+q)), p, q)
        for p, l in lower.items() for q, u in upper.items()
    )
    assert limit > 0
    rate = (lower[p] - 2*limit)/p
    assert rate == (upper[q] + 2*limit)/q and rate > 0
    phase = max(l - rate*i - limit for i, (l, _) in bounds.items() if l)
    # A fitting line at the closed limit. Actual causal inequalities are strict.
    assert all((not l or l - limit <= phase + rate*i) and phase + rate*i <= h + limit
               for i, (l, h) in bounds.items())
    return limit, rate, phase


def spreads(bounds, length):
    """Range of longest minus shortest block with a common choice at every cut."""
    assert length in (9, 27)
    cuts = range(9, 91, length)
    lo, hi = bounds[9]
    states = {(v, bounds[90][1], 0) for v in range(lo, hi)}
    for i in cuts[1:]:
        lo, hi = bounds[i]
        states = {
            (v, min(low, v-last), max(high, v-last))
            for last, low, high in states for v in range(max(last, lo), hi)
        }
    return {high - low for _, low, high in states}


def check():
    seen = set()
    for key, a, b in readings():
        assert key not in seen
        seen.add(key)
        assert a[2] == 3 and b[62] == 56 and a[89] in (102, 103)
        bounds = brackets(a, b)
        limit, _, _ = error_limit(bounds)
        assert limit >= Fraction(9, 58)
        yield key, a[89], limit, min(spreads(bounds, 9)), min(spreads(bounds, 27))
    assert len(seen) == 36


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    results = list(check())
    print("B marks at A90", Counter(r[1] for r in results))
    print("Error limits in B periods", min(r[2] for r in results), max(r[2] for r in results))
    for index, length in ((3, 9), (4, 27)):
        print(length, "minimum spreads", Counter(r[index] for r in results))
