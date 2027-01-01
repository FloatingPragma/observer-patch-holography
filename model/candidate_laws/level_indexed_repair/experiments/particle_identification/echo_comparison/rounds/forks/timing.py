"""Exact consequences of comparing two branches with a common return intake."""
from collections import Counter
from math import gcd


def turns(p):
    """The first payment is separate. Count turns at all interior sites."""
    return Counter(zip(p, p[1:], p[2:]))


def combine(*terms):
    total = Counter()
    for coefficient, vec in terms:
        for key, n in vec.items():
            total[key] += coefficient*n
    return {k: v for k, v in total.items() if v}


def difference(a, b):
    """Allow an arbitrary launch difference for each station and pair of doors."""
    assert a[0] == b[0] and a[1] != b[1] and a[-1] == b[-1]
    launch = (-1, a[0], min(a[1], b[1]), max(a[1], b[1]))
    sign = 1 if a[1] < b[1] else -1
    return combine((1, turns(a)), (-1, turns(b)), (sign, {launch: 1}))


def reduce_row(row, basis):
    """Eliminate pivots by integer arithmetic. Preserve zero tests and signs."""
    while row and (key := min(row)) in basis:
        old = basis[key]
        row = combine((old[key], row), (-row[key], old))
        if row:
            d = gcd(*row.values())
            if d > 1:
                row = {k: n//d for k, n in row.items()}
    return row


def span(pairs, equation=difference):
    basis = {}
    for a, b in sorted(pairs, key=lambda pair: (len(pair[0]), pair)):
        row = reduce_row(equation(a, b), basis)
        if row:
            if row[min(row)] < 0:
                row = {k: -n for k, n in row.items()}
            basis[min(row)] = row
    return basis


def potential(basis, contacts, unit):
    """unit is the cost of a six-step reference loop. Store six times each offset."""
    tree = {69: {}}
    edges = sorted(contacts)
    while True:
        old = len(tree)
        for t in edges:
            _, b, c = t
            if (b in tree) == (c in tree):
                continue
            u, v, s = (b, c, 1) if b in tree else (c, b, -1)
            tree[v] = combine((1, tree[u]), (6*s, {t: 1}), (-s, unit))
        if len(tree) == old:
            break
    for t in edges:
        _, b, c = t
        row = combine((6, {t: 1}), (-1, unit), (1, tree[b]), (-1, tree[c]))
        assert not reduce_row(row, basis), t
    return tree


def compass(basis, unit):
    """The first free coefficient of the reference is the sign convention."""
    pivot = reduce_row(unit, basis)
    assert pivot
    key = min(pivot)
    direction = 1 if pivot[key] > 0 else -1
    extended = dict(basis)
    extended[key] = {t: direction*n for t, n in pivot.items()}

    def sign(row):
        rest = reduce_row(row, basis)
        if not rest:
            return 0
        if min(rest) != key or reduce_row(rest, extended):
            return None
        return direction if rest[key] > 0 else -direction

    return sign
