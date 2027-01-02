"""Two relay reports and a separate failure. Exact checks for BIASED_MASKS.md."""

from fractions import Fraction as F
from itertools import product
from math import prod

BIASED = (3, 7, 6, 6, 3, 5, 7, 5)
STAR = ((0, 0), (4, 3), (3, 6), (7, 5))
READINGS = {
    0: (0, 4, 3, 7),
    1: (0, 5, 3, 6),
    2: (0, 6, 1, 7),
    5: (0, 5, 7, 2),
}
# Fair variants from FOUR_MASKS.md, checked here without loading that replay.
THREE = (0, 4, 1, 1, 2, 4, 2, 0)
FOUR = (0, 10, 0, 2, 11, 9, 3, 9, 2, 14, 7, 3, 10, 14, 7, 11)


def answer(pair, x):
    return pair[0] ^ (x & pair[1])


def force(n, star, flips):
    # Each comparison changes just one setting. The unchanged answers
    # identify each column and are the same at the two ends.
    words = range(1 << n)
    settings = {0}
    assert len(flips) == n
    for i, x in enumerate(flips):
        bit = 1 << i
        assert x in settings and not x & bit
        settings.add(x | bit)
        remote = [answer(pair, x) & ~bit for pair in star]
        assert len(set(remote)) == len(star)
        assert remote == [answer(pair, x | bit) & ~bit for pair in star]
    # Independently try all possible deterministic strategies against
    # the zero cells of the measured star rows.
    rows = {x: {answer(pair, x) for pair in star} for x in settings}
    assert len(rows[0]) == len(star)
    allowed = {
        pair
        for pair in product(words, repeat=2)
        if all(answer(pair, x) in row for x, row in rows.items())
    }
    assert allowed == set(star)


def complete(rates, table, star, eta, local):
    n = len(rates)
    words = range(1 << n)
    assert sum(table.values()) == 1 and min(table.values()) > 0
    prior = {
        (a, f): prod(local(i, a, f) for i in range(n))
        for a, f in product(words, repeat=2)
    }
    assert sum(prior.values()) == 1 and min(prior.values()) > 0
    assert all(prior[j] == eta * table[j] for j in star)
    # At each tuple the response is fixed before any setting is known.
    response = {}
    for pair, capacity in prior.items():
        keep = eta * table.get(pair, 0) / capacity
        assert 0 <= keep <= 1
        response[pair] = (keep, 0, 1 - keep) if pair in star else (0, keep, 1 - keep)
    outer = [
        prod(rate if (y >> i) & 1 else 1 - rate for i, rate in enumerate(rates))
        for y in words
    ]
    for x in words:
        target = [[F(0) for y in words] for _ in range(2)]
        for pair, weight in table.items():
            target[int(pair not in star)][answer(pair, x)] += weight
        assert [a + b for a, b in zip(*target)] == outer
        observed = [[F(0) for y in words] for _ in range(3)]
        for pair, capacity in prior.items():
            y = answer(pair, x)
            for label, prob in enumerate(response[pair]):
                if prob:
                    observed[label][y] += capacity * prob
        assert observed == [
            [eta * cell for cell in target[0]],
            [eta * cell for cell in target[1]],
            [(1 - eta) * cell for cell in outer],
        ]


def biased(r):
    c = ((1 - r) ** 2 - r) / r**2
    p = c / (1 + 2 * c)
    eta = r * (1 - r) ** 2
    assert F(1, 3) < r < F(1, 2) and 0 < p <= F(1, 4)
    assert eta == (1 + c * r) * r**2
    table = {(a, 0): (1 - 2 * p) / 4 for a in range(0, 8, 2)}
    table.update({(a, m): p / 4 for a, m in enumerate(BIASED)})
    assert len(table) == 12
    for x in range(8):
        assert sorted(answer(pair, x) for pair in enumerate(BIASED)) == list(range(8))
    for i in range(3):
        assert len({(a >> i & 1, f >> i & 1) for a, f in STAR}) == 4
    assert {x: tuple(answer(j, x) for j in STAR) for x in READINGS} == READINGS
    force(3, STAR, (0, 0, 1))

    def local(i, a, f):
        if i:
            return (1 - r if f >> i & 1 else r) / 2
        if f & 1:
            return p * (1 - r)
        return p * r + (0 if a & 1 else 1 - 2 * p)

    complete((p, F(1, 2), F(1, 2)), table, STAR, eta, local)
    print(f"Biased, p={p}, r={r}, exact success {eta}")


def fair(n):
    words = range(1 << n)
    if n == 3:
        masks = THREE
        chosen = (1, 2, 4)
        assert [masks[i] for i in chosen] == [4, 1, 2]
        r, eta = F(2, 3), F(4, 27)
    else:
        masks = [FOUR[i % 16] + (FOUR[i % 16] & 1) * ((1 << n) - 16) for i in words]
        chosen = (2, 5, 9, 14)
        assert [masks[i] % 16 for i in chosen] == [0, 9, 14, 7]
        for i in range(n):
            assert sum(masks[j] >> i & 1 for j in chosen) == 2
        r, eta = F(1, 2), F(1, 1 << n)
    star = [(a, masks[a]) for a in chosen]
    table = {pair: F(1, 1 << n) for pair in enumerate(masks)}
    force(n, star, (0,) * n)

    def local(i, a, f):
        return (1 - r if (f >> i) & 1 else r) / 2

    complete([F(1, 2)] * n, table, star, eta, local)
    print(f"Fair, n={n}, exact success {eta}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for root in (F(4, 11), F(3, 8), F(8, 21), F(21, 55)):
        biased(root)
    for wings in (3, 4, 5, 6):
        fair(wings)
