"""What can two marked chains tell us about their relative proper durations?"""

from bisect import bisect_left, bisect_right
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import accumulate, combinations, groupby, pairwise
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
PINS = {
    "plain": "bf30fda69dbd6fe8606da413e3b5b7b769c784e8c0e99e952a8128cf2e46c387",
    "separated": "5ad4cff219f06809aed219bee2dc7c3cc956c661039c0d6837894e69e885781d",
}


def records(name):
    raw = gzip.decompress((HERE / (name + ".json.gz")).read_bytes())
    if sha256(raw).hexdigest() != PINS[name]:
        raise ValueError("Check the record against the native replay")
    return json.loads(raw)


def ticks(book, reports, payer=None):
    """Credit and foreign mark at first issue after an eligible intake."""
    count = 0
    ticks = []
    for incoming, items in groupby(bytes.fromhex(book), lambda op: op % 8 >= 3):
        if incoming:
            slots = [op % 8 - 3 for op in items]
            assert len(slots) == len(set(slots)) and set(slots) <= {0, 1, 2}
            count += len(slots)
        elif count and (payer is None or payer in slots):
            ticks.append((count, reports[count - 1]))
    assert count == len(reports)
    return ticks


def last_known(x, y):
    """For each y tick, give the latest x tick it reports, or -1."""
    credits = [c for c, m in x]
    return [bisect_right(credits, m) - 1 for c, m in y]


def compare(x, y):
    return last_known(x, y), last_known(y, x)


def observations(row, auxiliary=True):
    pair = []
    for who, side, marks in zip(("0", str(row["B"])), row["side"], row["marks"], strict=True):
        payer = row["incoming"][who].index(side) if auxiliary else None
        pair.append(ticks(row["books"][who], marks, payer))
    return pair


def local_clocks(row, who):
    """Find one tick against two, both ways, at the same local issues."""
    home = str(who)
    reports = row["marks"][int(who != 0)]
    indexes = {}
    for slot, payer in enumerate(row["incoming"][home]):
        if payer >= 0:
            marks = ticks(row["books"][home], reports, slot)
            indexes[payer] = {credit: i for i, (credit, _) in enumerate(marks)}
    for p, q in combinations(sorted(indexes), 2):
        x, y = indexes[p], indexes[q]
        found = {}
        for start, stop in pairwise(sorted(x.keys() & y.keys())):
            counts = x[stop]-x[start], y[stop]-y[start]
            found.setdefault(counts, (start, stop))
        yield (p, q), found.get((1, 2)), found.get((2, 1))


def frontier(line):
    """The first report at each new high includes all the earlier ones."""
    last = -1
    for j, i in enumerate(line):
        assert i >= last
        if i > last:
            yield i, j
        last = i


def maximum(outward, inward):
    """Maximize (i-u)/(j-v) over B_v < A_u < A_i < B_j."""
    num, den, witness = 0, 1, None
    while True:
        # At the current fraction, seek a strictly better enclosure.
        # For a fixed i,j retain the best start among all u < i.
        best = candidate = None
        gain = pos = 0
        for i, j in outward:
            while pos < len(inward) and inward[pos][1] < i:
                v, u = inward[pos]
                point = (v*num-u*den, v, u)
                if best is None or point > best:
                    best = point
                pos += 1
            if best is None:
                continue
            score, v, u = best
            surplus = i*den-j*num+score
            if surplus > gain:
                gain, candidate = surplus, (u, i, v, j)
        if candidate is None:
            return Fraction(num, den), witness
        u, i, v, j = witness = candidate
        assert j > v
        # The fraction strictly increases among finitely many ratios.
        num, den = i-u, j-v


def crossings(left, right):
    for line, size in ((left, len(right)), (right, len(left))):
        if any(not -1 <= i < size for i in line) or any(i > j for i, j in pairwise(line)):
            raise ValueError("Invalid report sequence")
    if any(right[i] >= j for j, i in enumerate(left) if i >= 0):
        raise ValueError("Cyclic report order")
    return list(frontier(left)), list(frontier(right))


def bounds(left, right):
    """Return both enclosure ratios and their zero-based A then B endpoints."""
    a, b = crossings(left, right)
    alpha, first = maximum(a, b)
    beta, second = maximum(b, a)
    if second is not None:
        second = second[2:] + second[:2]
    return alpha, beta, first, second


def admits(left, right, x, y, num=1, den=1):
    """Test proposed proper durations against the span bound G = num / den."""
    if len(x)+1 != len(right) or len(y)+1 != len(left):
        raise ValueError("Supply one duration per interval")
    if min((*x, *y, den)) <= 0 or num < den:
        raise ValueError("Use positive durations and a span bound of at least one")
    tx = list(accumulate(x, initial=0))
    ty = list(accumulate(y, initial=0))
    forward, back = crossings(left, right)
    for i, j in forward:
        for v, u in back:
            assert i < u or j > v
            if i > u and den*(tx[i]-tx[u]) >= num*(ty[j]-ty[v]):
                return False
            if v > j and den*(ty[v]-ty[j]) >= num*(tx[u]-tx[i]):
                return False
    return True


def window(line, n):
    return [min(n-1, i) for i in line[:n]]


def forecast(left, right, d, length=513):
    """Test both directions. Count a missing tick separately from a wrong mark."""
    first = min(len(left), len(right))
    errors = scored = 0
    for line, lag in ((left, (d+1)//2), (right, (d-1)//2)):
        for k, last in enumerate(line):
            wrong = last != max(-1, k-lag)
            if wrong:
                first = min(first, k)
            if k < length:
                scored += 1
                errors += wrong
    return first, scored, errors


def doubles(left, right):
    """Starts of single B ticks enclosing at least two A ticks."""
    for v, stop in enumerate(left[1:]):
        start = bisect_left(right, v)
        if stop - start >= 2:
            yield v


def adjacent():
    for key, digest, pair in records("plain"):
        left, right = compare(*(ticks(book, m) for address, book, m in pair))
        a, b, x, y = bounds(left, right)
        counts = len(list(doubles(left, right))), len(list(doubles(right, left)))
        print("Adjacent", key[0], a, b, x, y, counts)


def separated():
    total = hits = 0
    for row in records("separated"):
        d = row["d"]
        left, right = compare(*observations(row))
        n, scored, misses = forecast(left, right, d)
        recovered = forecast(*compare(*observations(row, False)), d)[0]
        a, b, *_ = bounds(left, right)
        if n >= 513:
            low, high, *_ = bounds(window(left, 513), window(right, 513))
            assert low == high == Fraction(512-d, 512)
        print(row["level"], row["stock"], d, n, scored, misses, recovered, a, b)
        # A's intake is identical across the two B registrations.
        for who in ((0, row["B"]) if d == 3 else (row["B"],)):
            for payers, first, second in local_clocks(row, who):
                total += 1
                hits += int(first is not None and second is not None)
                if first is None or second is None or (row["level"], row["stock"], who) == (202, 4, 0):
                    print("Local", row["level"], row["stock"], who, payers, first, second)
    print("Both local comparisons", hits, "of", total)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    adjacent()
    separated()
