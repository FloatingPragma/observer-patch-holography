"""Test constant relative clock rates using only the two delivered mark sequences."""

from bisect import bisect_left
from collections import Counter
from fractions import Fraction
import gzip
from itertools import groupby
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


def intake_cuts(reader):
    """The local credit at the end of each run of receipts, including the opening cut."""
    cuts = [0]
    for receiving, entries in groupby(reader.word, key=lambda x: x % 8 >= 3):
        if receiving:
            cuts.append(cuts[-1] + len(list(entries)))
    assert cuts[-1] == len(reader.stamps) - 1
    return cuts


def intake_brackets(a, b, through=None):
    """Give all credits of one intake the same date and retain both directions."""
    x, y = intake_cuts(a), intake_cuts(b)
    assert set(a.stamps) <= set(y) and set(b.stamps) <= set(x)
    reach = [x.index(b.stamps[j]) for j in y]
    n = len(x) - 1 if through is None else x.index(through)
    result = {}
    for i in range(1, n+1):
        lo = y.index(a.stamps[x[i]])
        j = bisect_left(reach, i)
        hi = j if j < len(y) else None
        assert hi is None or lo < hi
        result[i] = lo, hi
    return result


def period_limits(bounds):
    """Lower and upper rate constraints from nested intervals in the marks."""
    rows = [(i, k, k-i) for i in bounds for k in bounds if i < k]
    lower = max(Fraction(bounds[k][0] - bounds[i][1], d)
                for i, k, d in rows if bounds[k][0] and bounds[i][1] is not None)
    upper = min(Fraction(bounds[k][1] - bounds[i][0], d)
                for i, k, d in rows if bounds[i][0] and bounds[k][1] is not None)
    assert lower > 0 and upper > 0
    return lower, upper


def date_receipts(bounds, shortest, longest):
    """Place A in B units with consecutive gaps in [shortest, longest] and strict reports."""
    lower, upper = period_limits(bounds)
    assert 0 < shortest <= longest and shortest < upper and lower < longest
    # Each positive lower report gives a function with two slopes.
    dates = {i: max(lo + (i-h)*(shortest if i >= h else longest)
                    for h, (lo, _) in bounds.items() if lo)
             for i in bounds}
    slack = min(bounds[i][1] - t for i, t in dates.items() if bounds[i][1] is not None)
    assert slack > 0
    return {i: t + slack/2 for i, t in dates.items()}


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
    limits = (period_limits(brackets(a, b)) for _, a, b in readings())
    print("Longest over shortest, product limits", Counter(lo/hi for lo, hi in limits))
    print("Error limits in B periods", min(r[2] for r in results), max(r[2] for r in results))
    for index, length in ((3, 9), (4, 27)):
        print(length, "minimum spreads", Counter(r[index] for r in results))
