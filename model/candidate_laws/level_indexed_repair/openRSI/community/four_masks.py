"""Exact visible signs and every erasure for the tables in FOUR_MASKS.md."""

from fractions import Fraction as F
from itertools import product
from math import prod

FOUR = (0, 10, 0, 2, 11, 9, 3, 9, 2, 14, 7, 3, 10, 14, 7, 11)
THREE = (0, 4, 1, 1, 2, 4, 2, 0)
WITNESS = (2, 5, 9, 14)


def mask(n, a):
    if n == 3:
        return THREE[a]
    f = FOUR[a % 16]
    return f + (f % 2) * (2**n - 16)


def check(n):
    size = 1 << n
    words = range(size)
    masks = [mask(n, a) for a in words]
    chosen_words = (1, 2, 4) if n == 3 else WITNESS
    for i in range(n):
        assert len({a & ~(1 << i) for a in chosen_words}) == len(chosen_words)
        assert {masks[a] >> i & 1 for a in chosen_words} == {0, 1}
    if n == 3:
        assert [masks[a] for a in chosen_words] == [4, 1, 2]
        assert set(masks) == {0, 1, 2, 4}
        r = F(2, 3)
        eta = F(4, 27)
    else:
        chosen = [masks[a] for a in WITNESS]
        assert [m % 16 for m in chosen] == [0, 9, 14, 7]
        assert all(sum(m >> i & 1 for m in chosen) == 2 for i in range(n))
        r = F(1, 2)
        eta = F(1, size)
    # Every tuple of deterministic lists is encoded by (a,m).
    # For each a and mask m the independent prior mass is q[m].
    q = [prod((1 - r if m >> i & 1 else r) / 2 for i in range(n)) for m in words]
    assert size * sum(q) == 1
    assert all(q[m] >= eta / size for m in masks)
    # Check the two successful labels and the separate failure at every outcome.
    for x in words:
        answers = [a ^ (x & masks[a]) for a in words]
        assert sorted(answers) == list(words)
        reports = [[F(0)] * size for _ in range(2)]
        failure = [F(0)] * size
        for a, m in product(words, repeat=2):
            outcome = a ^ (x & m)
            success = eta / size if m == masks[a] else F(0)
            if success:
                assert outcome == answers[a]
            reports[a in chosen_words][outcome] += success
            assert q[m] >= success
            failure[outcome] += q[m] - success
        for a, y in enumerate(answers):
            assert reports[a in chosen_words][y] == eta / size
            assert reports[a not in chosen_words][y] == 0
        assert all(w == (1 - eta) / size for w in failure)
    print(f"{n} wings, {size} settings and two reports, exact threshold {eta}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for wings in (3, 4, 5, 6):
        check(wings)
