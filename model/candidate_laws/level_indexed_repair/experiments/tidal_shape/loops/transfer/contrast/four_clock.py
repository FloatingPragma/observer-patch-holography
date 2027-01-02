"""What can nonnegative counters on four signed books agree on?"""

from collections import Counter, defaultdict
from itertools import combinations
from math import gcd

START = {149: 22, 112: 42, 186: 18, 190: 17}
NEIGHBORS = {149: (112, 186, 190), 112: (81, 141, 149),
             186: (145, 149, 233), 190: (149, 227, 237)}

# Each entry gives a pair of launch indices and an integer multiplier.
# Found on the records. The verifier below only uses integer arithmetic.
BALANCES = (
    {112: [(0, 1, -12), (0, 2, -3), (2, 5, 3), (5, 8, -11), (0, 7, 6)],
     186: [(0, 3, 8), (0, 9, 1), (1, 6, -1), (2, 5, -14), (2, 7, -6),
           (4, 9, 6), (6, 8, 7)],
     190: [(1, 2, -11), (2, 4, 3), (3, 6, 8), (4, 9, -3), (8, 9, -4)]},
    {112: [(0, 1, -8), (1, 5, 3), (2, 5, 1), (5, 8, -5), (3, 7, 2)],
     186: [(0, 3, 8), (1, 6, -3), (2, 5, -10), (2, 7, -1),
           (4, 9, 4), (6, 8, 3)],
     190: [(1, 2, -8), (2, 4, 2), (3, 6, 6), (4, 9, -2), (5, 7, -1), (8, 9, -2)]},
)


def rank(rows):
    """Integer elimination with primitive rows."""
    basis = {}
    for row in rows:
        for j in range(len(row)):
            if not row[j]:
                continue
            if j not in basis:
                divisor = gcd(*row)
                basis[j] = [x//divisor for x in row]
                break
            v = basis[j]
            row = [x*v[j]-row[j]*y for x, y in zip(row, v, strict=True)]
    return len(basis)


def intakes(word):
    # Between closes, the word starts with an issue and ends with a receipt.
    assert not word[0][0] and word[-1][0]
    return sum(not x[0] and y[0] for x, y in zip(word, word[1:]))


def last(word, close):
    return next(h for r, h in reversed(word[:close[1]]) if not r)


def comparisons(data, lab):
    """For each direction cancel a constant offset per matched service class."""
    w, _, rc, edges = data
    starts = {u: min(x[1] for (v, j), x in rc.items() if u == v and j >= i)
              for u, i in START.items()}
    launches = sorted(x for (u, _), x in rc.items() if u == 149 and x[1] >= starts[u])
    index = {x: j for j, x in enumerate(launches)}
    by_type = defaultdict(list)
    samples = misses = echoes = 0
    for x, y in sorted(edges):
        u, v = x[0], y[0]
        # At a first service, the receiver can recover the sender's
        # reverse-contact receipt count at launch from its own issues.
        assert w[u][:x[1]+1].count((1, v)) == w[v][:y[1]+1].count((0, u))
        samples += 1
        if 149 not in (u, v) or x[1] < starts[u] or y[1] < starts[v]:
            continue
        if v == 149:
            paid = [h for r, h in w[v][:y[1]+1] if not r]
            cycles, phase = divmod(len(paid), 3)
            assert paid.count(u) == cycles + (u in paid[:phase])
            misses += paid.count(u) != cycles
            echoes += 1
        position, tail = lab["service"](data, x, y)
        payers = lab["P"]["payers"](w, y)
        by_type[u, v, position, payers, tail].append((x, y))
    forward, reverse = {}, []
    for (u, v, _, _, _), pairs in by_type.items():
        for (x, y), (a, b) in combinations(pairs, 2):
            assert y[1] < b[1]
            sent = w[u][x[1]+1:a[1]+1]
            received = w[v][y[1]+1:b[1]+1]
            if u == 149:
                key = v, index[x], index[a]
                assert key not in forward
                forward[key] = sent, received
            else:
                n = sent.count((1, 149))
                excess = tuple(received.count((0, h))-n for h in NEIGHBORS[149])
                same = last(w[v], y) == last(w[v], b)
                reverse.append((excess, same, u))
    return forward, reverse, (samples, echoes, misses)


def isolate(forward):
    """Cancel arbitrary launch readings. Expose all but two weights per receiver."""
    variant = int((112, 0, 7) not in forward)
    dates = Counter()
    for u, triples in BALANCES[variant].items():
        costs = Counter()
        for i, j, c in triples:
            _, word = forward[u, i, j]
            assert word.count((1, 149)) == intakes(word) == j-i
            dates[i] += c
            dates[j] -= c
            for event in word:
                costs[event] += c
        assert costs[1, 149] == 0
        assert all(costs[r, h] > 0 for r in (0, 1) for h in NEIGHBORS[u]
                   if (r, h) != (1, 149))
    assert not any(dates.values())
    # These are the same two intervals at two receivers. They fix the ratios.
    for a, b, i, j in ((112, 190, 1, 2), (190, 186, 4, 9)):
        for u in (a, b):
            _, word = forward[u, i, j]
            assert word.count((1, 149)) == intakes(word) == j-i
    return variant


def residuals(forward):
    """Unknowns are the issue sum minus the common rate, four intake
    weights and three receipt weights at 149.
    """
    for (u, _, _), (sent, received) in forward.items():
        m = received.count((1, 149))
        assert all(sent.count((0, h)) == m for h in NEIGHBORS[149])
        yield (m, intakes(sent),
               *((m-intakes(received)) if u == h else 0 for h in NEIGHBORS[149]),
               *(sent.count((1, h)) for h in NEIGHBORS[149]))


def discrepancy(data, reverse):
    """Minimum worst return discrepancy with the forward readings exact.

    A rate of one per cycle fixes the scale. Nonnegative issue prices are
    allowed to vanish. Strict progress at every 149 close is tested separately.
    """
    classes = {v for v, _, _ in reverse}
    assert (1, 0, 0) in classes
    assert all(v[NEIGHBORS[149].index(u)] == 0 for v, _, u in reverse)
    assert all(not any(v) for v, same, _ in reverse if same)
    assert all(set(v) <= {0, 1} or set(v) <= {-1, 0} for v in classes)
    supports = {frozenset(i for i, x in enumerate(v) if x) for v in classes}
    if set().union(*supports) != {0, 1, 2}:
        # Only the price of an issue to 186 can be nonzero.
        assert set().union(*supports) == {0, 2}
        w, _, rc, _ = data
        i, j = (rc[149, k][1] for k in (40, 42))
        assert not any((0, 186) == x for x in w[149][i+1:j+1])
        return (0, 1)
    if max(map(len, supports)) == 1:
        return (1, 3)
    # A two-element support and a support covering the missing index
    # force at least 1/2. Put 1/2 on each of two never paired indices.
    assert max(map(len, supports)) == 2
    if any(frozenset(pair) not in supports for pair in combinations(range(3), 2)):
        return (1, 2)
    # All three pairs cover every price twice. Equal prices attain 2/3.
    return (2, 3)


def verify(data, lab):
    forward, reverse, counts = comparisons(data, lab)
    version = isolate(forward)
    assert rank(residuals(forward)) == 8
    best = discrepancy(data, reverse)
    return version, best, (*counts, len(reverse), sum(same for _, same, _ in reverse))
