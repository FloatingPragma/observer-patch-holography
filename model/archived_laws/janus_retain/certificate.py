"""Finite checks for the response optimum and the complete two-sign law."""

from functools import lru_cache
from itertools import product
import json

from ..janus import network
from ..janus_balance import menu, proof
from ..janus_balance.exact import Q
from ..janus_exchange.audit import check
from . import law

SIGNS = (1, -1)


@lru_cache(maxsize=8192)
def branches(tag, values, q, strength):
    code, table = law.question(tag, values, q, strength)
    check(code == law.balance.JOINT)
    # This enumerates both unused outlets and both orientations, including x.
    result = proof.probabilities(table, tag)
    z = law.inner(values, law.axis(q))
    check(result == [(1 + w * strength * z) / 2 for w in SIGNS])
    return result


def two_steps(p, q, r):
    start = law.axis(p)
    g, t = law.G, law.T
    z = menu.dot(p, q)
    same = menu.dot(q, r)
    for a, first in zip(SIGNS, branches(p, start, q, g), strict=True):
        one = law.update(start, q, a)
        check(law.inner(one, one) == 1)
        # Compare with the unnormalized moments of the complete public answers.
        dot_r = t * menu.dot(p, r) + ((1 - t) * z + a * g) * same
        for b, second in zip(
            SIGNS, branches(network.pole(q, a), one, r, g), strict=True
        ):
            pair = first * second
            check(4 * pair == 1 + a * g * z + b * g * dot_r)
            two = law.update(one, r, b)
            check(law.inner(two, two) == 1)
            if q == r and a == -b:
                check(two == start and pair == Q(1) / 5)
            yield a, b, pair, two


def exact_scores():
    # The first axis is fixed. Varying all preparations gives the same
    # incidence counts as varying that axis at any one preparation.
    q = 0
    once = twice = undo = Q()
    for p in network.ports:
        start = law.axis(p)
        for w, prob in zip(SIGNS, branches(p, start, q, law.G), strict=True):
            after = law.update(start, q, w)
            tag = network.pole(q, w)
            once += prob * branches(tag, after, p, Q(1))[0]
        for a, b, prob, after in two_steps(p, q, q):
            tag = network.pole(q, b)
            twice += prob * branches(tag, after, p, Q(1))[0]
            if a != b:
                undo += prob
                for j in network.ports:
                    check(branches(tag, after, j, Q(1))[0] == (1 + menu.dot(p, j)) / 2)
    result = (once / 12, twice / 12, undo / 12)
    check(result == ((2 + law.T) / 3, Q(14) / 15, Q(2) / 5))
    return [v.coefficients() for v in result]


def certificate():
    axes = menu.AXES
    # Every p, first request q and second request r, including oblique r.
    count = 0
    for p, q, r in product(network.ports, repeat=3):
        for a, b, prob, y in two_steps(p, q, r):
            check(prob > 0)
            count += 1
    # All deterministic local sign assignments on six axes.
    lengths = {}
    for signs in product(SIGNS, repeat=6):
        norm = sum(
            a * b * menu.dot(i, j)
            for i, a in zip(axes, signs, strict=True)
            for j, b in zip(axes, signs, strict=True)
        )
        check(norm <= menu.H * menu.H)
        if norm == menu.H * menu.H:
            check(
                any(
                    signs == tuple(network.side(p, j) for j in axes)
                    for p in network.ports
                )
            )
        lengths[norm] = lengths.get(norm, 0) + 1
    return dict(
        pairs=count,
        scores=exact_scores(),
        sign_counts=[[n.coefficients(), m] for n, m in sorted(lengths.items())],
    )


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
