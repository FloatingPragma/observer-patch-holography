"""Independent strategies and a complete table. See RARE_LIMIT.md."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product


def subsets(mask):
    here = mask
    while True:
        yield here
        if not here:
            return
        here = (here - 1) & mask


def root(x, n):
    # Outward rational bounds by bisection on a dyadic grid.
    lo, hi = F(0), F(2)
    assert lo <= x < hi**n
    for _ in range(60):
        mid = (lo + hi) / 2
        if mid**n <= x:
            lo = mid
        else:
            hi = mid
    assert lo**n <= x <= hi**n
    return lo, hi


def brackets(n, alpha, h, d, v):
    f = 1 - (1 - h) / 2 ** (n - 1)
    b0, b1 = root(1 - h * h, n)
    r0, r1 = root(alpha**n * f * f, 2 * n)
    low = ((1 + alpha) / (b1 + 2 * r1)) ** n
    high = ((1 + alpha) / (b0 + 2 * r0)) ** n
    den = 1 + alpha - 2 * alpha * d
    z = alpha * d
    rare = (1 - h * h) * (1 - z) ** (n - 1) * (1 - (n + 1) * z)
    shift = f * (v / (2 * d)) ** n
    assert rare > 0 and shift > 0
    B, B1 = root(rare, n)
    A, A1 = root(shift, n)
    lower = (den / (A1 + B1)) ** n
    upper = (den / (A + B)) ** n
    assert upper < 1
    # Lower bounds on product probabilities after division by the critical
    # success rate. At the two saturated types use exact powers instead.
    assert 1 / den > 2 * d
    plus = B * (1 / den - d) + A * (1 / den - 2 * d)

    def exact_test(j, k, mass):
        if j == n:
            assert mass == d**n * rare
        elif k == n:
            assert mass == d**n * shift
        else:
            assert mass < (d * B) ** j * (d * A) ** k * plus ** (n - j - k), (j, k)

    # Direct rational simulation just below the critical rate.
    q = d * den * B / (A + B)
    flip = d * den - q
    return low, high, lower, upper, q, flip, exact_test


def response(n, alpha, h, d, v, eta, q, flip, verify):
    full = (1 << n) - 1
    words = range(full + 1)
    error = alpha * d
    e = (v / 4) ** n
    count = int.bit_count

    def sign(mask):
        return (-1) ** count(mask)

    def diagonal(z, S):
        k = count(z)
        m = count(S ^ z)
        return d**k * (1 - d) ** (n - k) * error**m * (1 - error) ** (n - m)

    # A tuple (neg,change) gives negative set neg XOR (setting AND change).
    # Store success weights, before independent erasure.
    weights = defaultdict(F)
    law = {}

    def group(fixed, free, values, label):
        for K in subsets(free):
            per_tuple = sum(sign(J) * values[K | J] for J in subsets(free ^ K))
            assert per_tuple >= 0
            for orientations in subsets(K):
                for sigma in (-1, 1):
                    weights[fixed | orientations, K, (label, sigma)] += per_tuple / 2

    for S in words:
        item = (1 - h * h) * diagonal(full, S)
        law["rare", S] = (item, F(0))
        if count(S) <= n - 2:
            weights[S, 0, "rare"] += item
        elif count(S) == n - 1:
            for neg in (S, full):
                weights[neg, full ^ S, "rare"] += item
        else:
            weights[full, 0, "rare"] += (
                (1 - h * h) * d**n * (1 - error) ** (n - 1) * (1 - (n + 1) * error)
            )
    for z in range(1 << (n - 1)):
        other = full ^ z
        g = h if not z else F(1)
        portions = {z: {}, other: {}}
        for S in words:
            a, b = diagonal(z, S), diagonal(other, S)
            assert a * b == e * e
            w = a + g * g * b - 2 * g * e
            assert w >= 0
            for sigma in (-1, 1):
                law[(z, sigma), S] = ((a + g * g * b) / 2, sigma * g * e * sign(S))
            weights[S, full, (z, sign(S))] += 2 * g * e
            if z == 0:
                portions[z][S] = w
                continue
            for word, share in ((z, a), (other, b)):
                cost = w * share / (a + b)
                if word & S == word:
                    portions[word][S ^ word] = cost
                else:
                    for sigma in (-1, 1):
                        weights[S, 0, (z, sigma)] += cost / 2
        if z:
            for word in (z, other):
                group(word, full ^ word, portions[word], z)
        else:
            for first in (0, 1):
                values = {J: portions[0][first | J] for J in subsets(full ^ 1)}
                group(first, full ^ 1, values, z)

    # Sum product probabilities over the fine instructions, keep every failure.
    used = defaultdict(F)
    joint = {}
    for (neg, K, label), mass in weights.items():
        assert mass >= 0
        used[neg, K] += eta * mass
        joint[neg, K, label] = eta * mass
    plus = 1 - q - 2 * flip
    assert min(plus, flip, q) > 0
    marginal = d + error - 2 * d * error
    assert q + flip == marginal
    for neg, K in product(words, repeat=2):
        j, k = count(neg & ~K), count(K)
        cap = q**j * flip**k * plus ** (n - j - k)
        verify(j, k, used[neg, K] / eta)
        assert cap >= used[neg, K], (n, neg, K)
        joint[neg, K, "fail"] = cap - used[neg, K]
    assert sum(joint.values()) == 1
    assert sum(weights.values()) == 1
    actual = defaultdict(F)
    labels = {label for label, _ in law}
    assert len(labels) == 2**n + 1
    for (neg, K, label), mass in joint.items():
        for x in words:
            actual[x, neg ^ (x & K), label] += mass
    for x, S in product(words, repeat=2):
        for label in labels:
            base, cross = law[label, S]
            prob = eta * (base + sign(x) * cross)
            assert actual[x, S, label] == prob >= 0
        neutral = marginal ** count(S) * (1 - marginal) ** (n - count(S))
        assert actual[x, S, "fail"] == (1 - eta) * neutral
        assert sum(actual[x, S, label] for label in labels) == eta * neutral
    print(n, "sources,", len(actual), "entries matched at", eta)


def check():
    # Uniform estimates for the parameter interval in the proof.
    assert F(97, 100) ** 3 < 1 - F(2, 5) ** 3
    assert F(907, 1000) ** 3 < F(3, 4)
    assert F(577, 1000) ** 2 < F(1, 3)
    assert F(7, 5) / (F(97, 100) + 2 * F(907, 1000) * F(577, 1000)) < F(7, 10)
    assert F(2, 5) < (F(7, 10) * F(907, 1000)) ** 2
    assert max(F(7, 5) * F(7, 10) ** 2, F(7, 10)) < 1 - F(2, 5) ** 3

    for n, h in ((3, F(17, 100)), (4, F(1, 16)), (3, F(0)), (3, None)):
        if h is None:
            # RARE.md, with the empty label split by a private fair coin.
            h = F(0)
            alpha, d, v = F(10, 29), F(1, 50), F(168, 3625)
        else:
            alpha = F(9, 25)
            assert h * h <= alpha**n
            ratio = 1 - F(1, 10**10)
            d = (1 - ratio**2) / (1 - alpha * ratio**2)
            assert (1 - d) == ratio**2 * (1 - alpha * d)
            v = 4 * d * F(3, 5) * ratio * (1 - alpha * d)
        c = 1 - 2 * alpha * d
        assert v**2 == 4 * d * (1 - d) * (1 - c * c)
        low, high, lower, upper, q, flip, verify = brackets(n, alpha, h, d, v)
        assert low < high < lower < upper and upper**2 * 2**n < 1
        if d == F(1, 50):
            assert F(27824127, 10**8) < lower < upper < F(27824128, 10**8)
        if n == 3 and h:
            assert F(27132290, 10**8) < low < high < F(27132291, 10**8)
            assert upper < F(2713230, 10**7)
            eta = F(2713228, 10**7)
        else:
            eta = F(int(lower * 10**6) - 1, 10**6)
        assert 0 < eta < lower
        response(n, alpha, h, d, v, eta, q, flip, verify)
        print("Limit and finite threshold (rounded):", float(high), float(upper))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
