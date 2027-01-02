"""Exact three-copy mixture and all-budget positive expansion."""

from fractions import Fraction as Q
from itertools import product
from math import prod


def cubic(r, s):
    return (1 + s) * r**3 - 2 * s * r**2 - s * (1 - s)


def triple():
    assert cubic(2 * Q(4406340552, 10**10), Q(1, 2)) < 0
    assert cubic(2 * Q(4406340553, 10**10), Q(1, 2)) > 0
    # Verify the polynomial identities in (r,s) after clearing 1-s.
    # Each side has degree at most three in each variable.
    for r, s in product(map(Q, range(4)), repeat=2):
        mass = [Q(0)] * 8
        mass[7] += s * (1 - s)  # Good first table, all rates high.
        for partner in (1, 2):
            mass[7] += s * r**2 * (1 - r)
            mass[1 + (1 << partner)] += (1 - s) * r**2 * (1 - r)
        mass[6] += (1 - s) * r**2 * (1 - r)
        for h in range(3):
            mass[1 << h] += (1 - s) * r * (1 - r) ** 2
        mass[0] += (1 - s) * (1 - r) ** 3
        for mask, v in enumerate(mass):
            n = mask.bit_count()
            want = (1 - s) * r**n * (1 - r) ** (3 - n)
            assert want - v == (cubic(r, s) if mask == 7 else 0)
    # The old three-copy bound lies below the root. Degree <= 5
    # after clearing the denominator.
    for s in map(Q, range(6)):
        old = 3 * s / (1 + 2 * s)
        assert cubic(old, s) * (1 + 2 * s) ** 3 == (
            -s * (1 - s) * (1 + 6 * s + 3 * s**2 + 8 * s**3)
        )
    print("Three-copy product masses, old bound and root bracket verified.")


def lift(u, beta, m):
    """Weights on endpoint and forced-failure tuples, before normalization."""
    zeros = [i for i, a in enumerate(u) if a is None]
    live = [i for i, a in enumerate(u) if a is not None and 0 < a < 1]
    assert sum(x for x in u if x is not None) <= m
    if not live:
        assert u.count(1) <= m
        return {u: (1 - beta) ** u.count(1)}
    i = live[0]
    a = u[i]
    if len(live) == 1:
        terms = [((0,), 1 - a), ((1,), a)]
    else:
        b = u[live[1]]
        x, y = min(1, a + b), max(0, a + b - 1)
        w = (a - y) / (x - y)
        terms = [
            ((x, y), w),
            ((y, x), 1 - w),
            ((None, None), (a * b - x * y) * beta**2),
        ]
    out = {}
    for pair, w in terms:
        assert w > 0
        child = list(u)
        for k, v in zip(live, pair):
            child[k] = v
        assert all(child[j] is None for j in zeros)
        for key, val in lift(tuple(child), beta, m).items():
            out[key] = out.get(key, 0) + w * val
    return out


def witness(rates, subset, m, q, beta):
    def moment(J):
        return prod(rates[i] for i in J)

    return (len(subset) - m * beta) * moment(subset) <= q * sum(
        moment(subset - {h}) for h in subset
    )


def example(entries, m):
    # Choose rational q,P to check the general lift, independently of the cubic.
    q, P = Q(1, 4), Q(7, 16)
    beta = 1 - q / P
    u = tuple(map(Q, entries))
    target = tuple(q / (1 - beta * a) for a in u)
    J = {i for i, a in enumerate(u) if a}
    assert witness(target, J, m, q, beta) == (sum(u) <= m)
    if sum(u) > m:
        return
    norm = prod(1 - beta * a for a in u)
    endpoints = {None: Q(0), 0: q, 1: P}
    mixed = {
        tuple(endpoints[a] for a in key): w / norm
        for key, w in lift(u, beta, m).items()
    }
    assert sum(mixed.values()) == 1
    assert all(sum(p > q for p in r) <= m and witness(r, J, m, q, beta) for r in mixed)
    for pattern in product((0, 1), repeat=len(u)):

        def probability(r):
            return prod(
                p if success else 1 - p for p, success in zip(r, pattern, strict=True)
            )

        assert sum(w * probability(r) for r, w in mixed.items()) == probability(target)


def check():
    triple()
    for n in range(3, 7):
        example([Q(3, n)] * n, 3)
    for m in (1, 2, 3):
        for a, b in product([Q(i, 5) for i in range(6)], repeat=2):
            example((a, b, Q(1, 5), Q(3, 5)), m)
    print("Full flag distributions and separating inequalities checked.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
