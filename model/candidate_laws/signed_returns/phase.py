"""Clock extraction uses only consecutive triples in one listener's inbox."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations

COS = (F(1, 2), F(5, 9))


def recover(raw, at_root, stripe_sum):
    # The colour sum vanishes. The colour at the centre is two.
    stripe = stripe_sum * sum(raw)
    return (raw[at_root] - stripe) / 2, stripe


def sequence(c, r):
    a = b = F(1)
    for _ in range(r):
        yield b
        a, b = b, 2 * c * b - a


def product(x, y, c):
    """Phase difference as (cos, sin divided by the one-step sine)."""
    a, b = x
    p, q = y
    return (
        (a * p + b * q - c * (a * q + b * p)) / (2 - 2 * c),
        (b * p - a * q) / (2 - 2 * c),
    )


@lru_cache(None)
def expected(d):
    def power(c):
        real, imag = F(1), F(0)
        for _ in range(d):
            real, imag = c * real - (1 - c * c) * imag, real + c * imag
        return real, imag

    return tuple(power(c) for c in COS)


def observe(first, last):
    return tuple(product(x, y, c) for x, y, c in zip(zip(*first), zip(*last), COS))


def distance2(a, b):
    return max(
        (x - r) ** 2 + (1 - c * c) * (y - s) ** 2
        for (x, y), (r, s), c in zip(a, b, COS)
    )


def decode(value, span):
    # Bound below covers every independent error <=1/128 per input report.
    return [t for t in range(span + 1) if distance2(value, expected(t)) < F(1, 100)]


def certificate(span):
    for c, k in zip(COS, (2, 3)):
        assert F(k, 128) ** 2 * (1 + c) / (1 - c) <= F(3, 64) ** 2
    assert 2 * F(3, 64) + F(3, 64) ** 2 < F(1, 10)
    if span:
        assert min(
            distance2(expected(i), expected(j))
            for i, j in combinations(range(span + 1), 2)
        ) > F(1, 25)


def read(d, adj, root, coord, radius, *, control=False):
    """Audit the clean calibration and the bounded detector on each inbox."""
    from .chart import modes

    theory = list(zip(*(sequence(c, radius) for c in COS)))
    certificate(radius - 2)
    result = []
    for v in adj[root]:
        sources = adj[v]
        stripe_sum = sum(modes(coord[i])[1] for i in sources)
        assert abs(stripe_sum) == 1
        assert sum(modes(coord[i])[0] for i in sources) == 0
        traces = [d[i, v] for i in sources]
        raw = list(zip(*traces))
        exact = []
        rounded = []
        receipts = []
        for triple in raw:
            nums = [q for _, _, q in triple]
            exact.append(recover(nums, sources.index(root), stripe_sum))
            rounded.append(
                recover(
                    [F(round(64 * q), 64) for q in nums],
                    sources.index(root),
                    stripe_sum,
                )
            )
            receipts.append(max(t for _, t, _ in triple))
        pairs = aliases = wrong = rejected = 0
        n = min(radius, len(exact))
        if not control:
            assert exact[:n] == theory[:n]
        for i, j in combinations(range(max(0, n - 1)), 2):
            clean = observe(exact[i : i + 2], exact[j : j + 2])
            measured = observe(rounded[i : i + 2], rounded[j : j + 2])
            possible = decode(measured, radius - 2)
            if not control:
                assert clean == expected(j - i)
                assert possible == [j - i]
                assert distance2(clean, measured) < F(1, 100)
            rejected += not possible
            wrong += bool(possible and possible != [j - i])
            pairs += 1
            aliases += j - i >= 6
        result.append(
            {
                "listener": v,
                "count": n,
                "missing": radius - n,
                "late": len(raw) - n,
                "credits": receipts[:n],
                "pairs": pairs,
                "aliases": aliases,
                "wrong": wrong,
                "rejected": rejected,
            }
        )
    return result
