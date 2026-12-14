"""Entropy in repeated matching records on the five-holder release."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations, product
import json
from math import factorial
from pathlib import Path

from . import contact_clock as clock


OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
WORDS = tuple(product(range(3), repeat=5))


def control(word):
    # Normalized projector onto the symmetric five, or an antisymmetric
    # triple and pair on a uniformly chosen partition. Only diagonals here.
    sym = 1
    for n in Counter(word).values():
        sym *= factorial(n)
    good = sum(
        len({word[i] for i in triple}) == 3
        and len({word[i] for i in set(range(5)) - set(triple)}) == 2
        for triple in combinations(range(5), 3)
    )
    return F(4, 9) * F(sym, 120 * 21) + F(5, 9) * F(good, 10 * 6 * 2 * 3)


def reference():
    diag = clock.kernel().diagonal()
    assert all(complex(z) == int(z.real) for z in diag)
    return {
        w: F(clock.DEN + int(z.real), 243 * clock.DEN)
        for w, z in zip(WORDS, diag, strict=True)
    }


@cache
def log_bounds(x):
    """Enclose ln x by the odd-power series and geometric absolute tail."""
    assert x > 0
    y = (x - 1) / (x + 1)
    n = 18
    mid = 2 * sum(y**k / k for k in range(1, 2 * n, 2))
    err = 2 * abs(y) ** (2 * n + 1) / ((2 * n + 1) * (1 - y * y))
    return mid - err, mid + err


def score(terms):
    """Interval for sum of weights times surprisal. Exact rational inputs."""
    lo = hi = F(0)
    for weight, p in terms:
        x, y = log_bounds(p)
        lo += min(-weight * x, -weight * y)
        hi += max(-weight * x, -weight * y)
    return lo, hi


def residual(ref, delta, n, absolute=False):
    """Tangent of information still missing about 481's original colour."""
    assert n >= 2
    for a, b, k, e in product(range(3), repeat=4):
        candidates = [(a, b, x, k, e) for x in range(3) if x != k]
        total = sum(ref[w] for w in candidates)
        # No central exchange until the last visit. Each intervening
        # outer turn must put k at the next leader.
        chance = (
            F(1, 2) ** (n - 1)
            * F((a == k) + (b == k), 2) ** (n // 2)
            * F(1 + (e == k), 2) ** ((n - 1) // 2)
        )
        for w in candidates:
            d = abs(delta[w]) if absolute else delta[w]
            yield d * chance, ref[w] / total


def scaled(bounds):
    lo, hi = bounds
    assert lo <= hi
    return [lo * UNIT // 1, -((-hi * UNIT) // 1)]


def certificate():
    ref = reference()
    delta = {w: control(w) - F(1, 243) for w in WORDS}
    assert sum(ref.values()) == 1 and sum(delta.values()) == 0
    # The entropy of each unequal-contact decision cancels in this
    # particular difference at every visit. Check the ten pairs.
    for i, j in combinations(range(5), 2):
        assert sum(d for w, d in delta.items() if w[i] != w[j]) == 0
    full = score((delta[w], 243 * ref[w]) for w in WORDS)
    out = {}
    for n in range(2, 5):
        lo, hi = score(residual(ref, delta, n))
        out[str(n)] = scaled((full[0] - hi, full[1] - lo))
    tail = score(residual(ref, delta, 4, absolute=True))[1]
    return dict(
        with_final_census=scaled(full),
        visits=out,
        from_four_on=scaled((full[0] - tail, full[1] + tail)),
    )


def mean_odd(d):
    # Four common bases average Pr(different) to (1 + odd)/2.
    return (
        sum(
            (
                (2 * sum(p for w, p in d.items() if w[i] != w[j]) - 1)
                for i, j in combinations(range(5), 2)
            ),
            F(0),
        )
        / 10
    )


def read():
    ref = reference()
    excess = mean_odd(ref) - F(1, 3)
    assert mean_odd({w: control(w) for w in WORDS}) == F(1, 3)
    return dict(
        chart=json.loads(clock.OUT.read_bytes())["chart"],
        reference_sha256=sha256(clock.WITNESS.read_bytes()).hexdigest(),
        settings="one fixed common basis per trial, A first, all answers",
        unit=UNIT,
        control_minus_blank_nats=certificate(),
        blank_minus_reference_rate_in_bits=str(-excess),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
