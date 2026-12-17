"""A strict-source calibration and a closed four-home phase comparison."""

import json
from cmath import exp
from itertools import pairwise, permutations, product
from math import asin, cos, hypot, pi, sin, sqrt

from ... import dynamics as v
from . import guide

ROUTE = guide.PATH[-4:]
SLOTS = tuple(sorted(ROUTE).index(i) for i in ROUTE)
EDGES = tuple(pairwise(SLOTS))
U = (4, 4, 4, 4)


def change(old, new):
    return tuple(new.count(i) - old.count(i) for i in range(7))


def reactions():
    return sorted(
        {
            change((a, b), (t.left, t.right))
            for a, b in product(range(7), repeat=2)
            for t in v.write(a, b)
        }
    )


def pair(word, mark=False):
    """An isolated final link with three parked positives to the left."""
    pair_edges = ((0, 1),)
    state = v.primary(word, pair_edges, (0,))
    if mark:
        state = {(w, e, tape + (e,)): z for (w, e, tape), z in state.items()}
    out = v.distribution(v.release(state, pair_edges, 1))
    return float(out[(4, 5), (3,)])


def predict(p, strict):
    # Short branch, equal exposure on all contacts.
    r = (strict - 0.5) / p
    g = asin(sqrt(p) * hypot(1, r)) / hypot(1, r)
    chi = 2 * g * r / 9
    d = 4 * chi
    w = hypot(g, d)
    stay = exp(-1j * (5 * g + 38 * chi)) * (cos(w) - 1j * d * sin(w) / w)
    return g, chi, stay


def colours():
    for a, b, c in permutations((1, 2, 3)):
        sign = (-1) ** ((a > b) + (a > c) + (b > c))
        yield (a, b, c, 5), sign / sqrt(6)


def quartet(mark=False):
    """Two neutral four-single branches. One primary tape, linked electric terms."""
    source = {}
    for word, z in [(U, 1), *colours()]:
        fields = tuple(sum(v.Q[k] for k in word[:j]) for j in (1, 2, 3))
        source[tuple(word[SLOTS.index(i)] for i in range(4)), fields, ()] = z / sqrt(2)
    for k, (i, j) in enumerate(EDGES):
        source = v.visit(source, (i, j, k))
    assert len({tape for _, _, tape in source}) == 1
    if mark:
        source = {(w, e, tape + (e[0],)): z for (w, e, tape), z in source.items()}
    return {
        (tuple(w[i] for i in SLOTS), e, t): z
        for (w, e, t), z in v.release(source, EDGES, 3).items()
    }


def ports(state):
    """Four supplementary joint projectors, with no arrival selection."""
    rates = []
    for phase in (1, -1, 1j, -1j):
        rate = 0
        for tape in {key[2] for key in state}:
            u = state.get((U, (0, 0, 0), tape), 0)
            b = sum(z * state.get((w, (1, 2, 3), tape), 0) for w, z in colours())
            rate += abs(u + phase.conjugate() * b) ** 2 / 2
        rates.append(float(rate))
    return rates


def report():
    links, _, _ = guide.registration()
    assert SLOTS == (0, 2, 1, 3)
    depths = [links[k, k + 1] for k in range(6, 9)]
    assert depths == [4, 5, 43]
    p, a = pair((5, 4)), pair((6, 0))
    g, chi, stay = predict(p, a)
    full = quartet()
    marked = quartet(True)
    # In the alternative allocation a 4 earns +s and a 5 earns -s per visit.
    s = pi / 15
    offset = {
        (w, e, t): z * exp(-3j * s * (w.count(4) - w.count(5)))
        for (w, e, t), z in full.items()
    }
    sharp = v.distribution(full)
    for control in (marked, offset):
        alt = v.distribution(control)
        assert (
            alt.keys() == sharp.keys()
            and max(abs(alt[k] - p0) for k, p0 in sharp.items()) < 1e-12
        )
    return {
        "manifest": guide.stream.PIN,
        "homes": list(ROUTE),
        "ranks": depths,
        "primary_changes": [list(row) for row in reactions()],
        "calibration": {
            "sharp": p,
            "strict": a,
            "copied": pair((6, 0), True),
            "g": g,
            "chi": chi,
        },
        "prediction": {"B_moves": 1 - abs(stay) ** 2, "return": [stay.real, stay.imag]},
        "last_positive_per_equal_sum": float(
            sum(z for (word, _), z in sharp.items() if word[-1] in (1, 2, 3))
        ),
        "supplied_ports": {
            "ordinary": ports(full),
            "copied": ports(marked),
            "shift": ports(offset),
        },
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
