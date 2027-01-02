"""Exact checks for FOUR.md. Run with python3 -IBS four.py."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod


def signs(n):
    return tuple(product((1, -1), repeat=n))


ROWS = tuple((1, x, y, x * y) for x, y in signs(2))
LABELS = (signs(3), tuple(b for b in signs(3) if prod(b) == -1))
MIXED = 4  # Pure types use indices 0 through 3.


def response(word):
    """Twice the four Walsh coefficients and the type of one sign list."""
    sums = tuple(sum(a * x[i] for a, x in zip(word, ROWS)) for i in range(4))
    assert all(v % 2 == 0 for v in sums)
    twice = tuple(v // 2 for v in sums)
    if all(abs(v) == 1 for v in twice):
        assert prod(twice) == -1
        return twice, MIXED
    assert sorted(map(abs, twice)) == [0, 0, 0, 2]
    return twice, next(i for i, v in enumerate(twice) if v)


LISTS = {word: response(word) for word in signs(4)}


def per_attempt():
    """Check all 16 x 16 x 8 label scores before the relay selects."""
    assert Counter(t for _, t in LISTS.values()) == {0: 2, 1: 2, 2: 2, 3: 2, MIXED: 8}
    for (a, i), (c, j), b in product(LISTS.values(), LISTS.values(), LABELS[0]):
        first = sum(b[k] * a[k] * c[k] for k in range(3))
        score = first - prod(b) * a[3] * c[3]
        limit = 2 if MIXED in (i, j) else 4 * (i == j)
        assert score <= limit
        if i == j == MIXED:
            # Dropping H_4 would allow 3/4 instead of 1/2.
            assert abs(score) == 2
            if first == 3:
                assert score == 2


def asymmetric_priors():
    """Check (2) for all pairs of source laws with masses in sixths."""
    n = 6
    laws = [p for p in product(range(n + 1), repeat=5) if sum(p) == n]
    for p, q in product(laws, repeat=2):
        # Scale r, ell and D by 4n. Choose ell at its largest allowed value.
        lower = 2 * min(p[i] + q[i] for i in range(3))
        r = lower + p[MIXED] + q[MIXED]
        difference = 2 * (p[MIXED] - q[MIXED])
        match = 16 * sum(p[i] * q[i] for i in range(4))
        upper = 2 * lower**2 + (4 * n - 2 * r) ** 2
        assert 3 * match + difference**2 <= 3 * upper


def boundary(r):
    """Return the mixed probability g and the minimum rate at fixed r."""
    u = 1 - 2 * r
    g = r * r / u - u
    rate = 3 * r * r + g - g * g / 2
    match = 2 * (r - g / 2) ** 2 + u * u
    assert rate == 6 * r * r - match == match + 2 * g - g * g
    assert (2 * rate - 1) * u**2 == 15 * r**4 + 12 * r**3 - 42 * r**2 + 24 * r - 4
    return g, rate


def source(r):
    """Independent copies of this distribution go to the two arms."""
    if r < F(1, 3):
        masses = (F(1, 3),) * 3 + (F(0), F(0))
        rate, accept = 3 * r**2, 9 * r**2
    else:
        g, rate = boundary(r)
        masses = (r - g / 2, r - g / 2, 1 - 2 * r, F(0), g)
        accept = F(1)
    law = {word: masses[i] / (8 if i == MIXED else 2) for word, (_, i) in LISTS.items()}
    assert min(law.values()) >= 0 and sum(law.values()) == 1
    assert 0 <= rate <= 1 and 0 <= accept <= 1
    return law, rate, accept


def relay(left, right, labels, accept, extra):
    """Choose labels using only the two source lists and private randomness."""
    a, i = LISTS[left]
    c, j = LISTS[right]
    if i == j == MIXED:
        axes = (0, 1)
    elif MIXED in (i, j) or i == j:
        axes = (min(i, j),)
    else:
        axes = ()
        accept = F(0)
    allowed = [b for b in labels if all(b[k] * a[k] * c[k] > 0 for k in axes)]
    assert allowed
    # Draw extra successes uniformly from the remaining failures.
    law = {b: (1 - accept) * extra / len(labels) for b in labels}
    for b in allowed:
        law[b] += accept / len(allowed)
    law[None] = (1 - accept) * (1 - extra)
    assert min(law.values()) >= 0 and sum(law.values()) == 1
    return law


def observe(r, extra, labels):
    """Generate every P(A,b,C | x,z), including failures. Check the moments separately."""
    law, rate, accept = source(r)
    eta = rate + (1 - rate) * extra
    table = Counter()
    for left, right in product(law, repeat=2):
        weight = law[left] * law[right]
        if not weight:
            continue
        for b, chance in relay(left, right, labels, accept, extra).items():
            if not chance:
                continue
            mass = weight * chance
            for x, z in product(range(4), repeat=2):
                table[x, z, left[x], b, right[z]] += mass
    moments = Counter()
    for b in (*labels, None):
        for x, z in product(range(4), repeat=2):
            row = {(a, c): table[x, z, a, b, c] for a, c in signs(2)}
            if b is None:
                assert all(w == (1 - eta) / 4 for w in row.values())
                continue
            assert sum(row.values()) == eta / len(labels)
            assert sum(a * w for (a, c), w in row.items()) == 0
            assert sum(c * w for (a, c), w in row.items()) == 0
            factors = tuple(
                v * y * t for v, y, t in zip((*b, prod(b)), ROWS[x], ROWS[z])
            )
            target = r**2 * sum(factors[:3])
            for (a, c), w in row.items():
                assert w == (eta + a * c * target) / (4 * len(labels))
            mean = sum(a * c * w for (a, c), w in row.items())
            for i, factor in enumerate(factors):
                moments[b, i] += factor * mean / F(16)
        if b is not None:
            assert all(moments[b, i] == r**2 / len(labels) for i in range(3))
            assert moments[b, 3] == 0


def check():
    per_attempt()
    asymmetric_priors()
    # Five distinct nodes identify each degree <= 4 polynomial after clearing u^2.
    # The identity includes r = sqrt(2)-1, where g = 2r and types 1,2 disappear.
    nodes = (F(1, 3), F(7, 20), F(3, 8), F(2, 5), F(41, 100))
    assert len(set(nodes)) == 5 and all(
        F(1, 3) <= r and (1 + r) ** 2 < 2 for r in nodes
    )
    for labels in LABELS:
        for r in (*nodes, F(0), F(1, 4)):
            observe(r, F(0), labels)
        for r, extra in product((F(1, 4), F(3, 8)), (F(1, 3), F(1))):
            observe(r, extra, labels)
    lo, hi = F(3535627091707, 10**13), F(3535627091708, 10**13)
    assert boundary(lo)[1] < F(1, 2) < boundary(hi)[1]
    assert F("0.750039535896") < 6 * lo**2 < 6 * hi**2 < F("0.750039535898")
    print(
        "All label tables and four moments verified. At rate 1/2, V* = 0.7500395359 rounded."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
