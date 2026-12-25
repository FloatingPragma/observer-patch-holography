"""An exact closed sequence in the measured affine response, before sampling."""

from functools import lru_cache
from itertools import product
import json

from ..janus import network
from ..janus_balance import menu
from ..janus_balance.exact import Q, ROOT
from ..janus_exchange.audit import check
from . import law

SHORT = (0, 0, 8, 9, 2, 2)
LONG = (0, 0, 2, 4, 1, 7, 3, 3)
REST = (Q(1), (Q(),) * 6)


def apply(pair, q):
    # The joint response divided by the common branch factor 1/sqrt(5).
    a, y = pair
    k = law.axis(q)
    z = law.inner(y, k)
    b = (a + (ROOT - 2) * z) / 2
    return (ROOT * a + z) / 2, tuple(x + b * u for x, u in zip(y, k, strict=True))


@lru_cache(maxsize=4096)
def transform(p, word):
    if not word:
        return REST if p is None else (Q(1), law.axis(p))
    return apply(transform(p, word[:-1]), word[-1])


def phase(word):
    check(transform(None, word) == REST)
    tr = Q()
    for i in menu.AXES:
        weight, y = transform(i, word)
        check(weight == 1 and law.inner(y, y) == 1)
        tr += law.inner(y, law.axis(i)) / 2
    return (tr - 1) / 2


def shortest():
    # A reduced return splits into two different reduced paths of length
    # at most ceil(length/2) with the same image of the balanced input.
    seen = {REST: ()}
    level = [()]
    ties = 0
    best = None
    for d in (1, 2, 3):
        more = []
        for prefix, q in product(level, network.ports):
            if prefix and network.opp[q] == prefix[-1]:
                continue
            word = prefix + (q,)
            point = transform(None, word)
            if point in seen:
                check(d == 3 and len(seen[point]) == 3)
                best = (seen[point], word)
                ties += 1
            else:
                seen[point] = word
            more.append(word)
        level = more
    check(best is not None)
    return dict(counts=[1, 12, 132, len(level)], repeated_endpoints=ties)


def expected(word):
    # Sum 64 labelled alternatives *before* conditioning on the return.
    prob = score = closed = conditional = Q()
    for signs in product((1, -1), repeat=len(word)):
        path = tuple(network.pole(q, w) for q, w in zip(word, signs, strict=True))
        a, y = transform(1, path)
        z = law.inner(y, law.axis(0))
        prob += a
        score += z
        same = len(set(signs)) == 1
        check((transform(None, path) == REST) == same)
        if same:
            check(a == 1)
            closed += a
            conditional += z
    check(prob == 125 and closed == 2)
    return [
        v.coefficients() for v in (closed / prob, conditional / closed, score / prob)
    ]


def certificate():
    return dict(
        search=shortest(),
        cosines=[phase(w).coefficients() for w in (SHORT, LONG)],
        forward=expected(SHORT),
        reverse=expected(SHORT[::-1]),
    )


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
