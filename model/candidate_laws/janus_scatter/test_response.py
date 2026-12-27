"""An opening at 4 and its projection onto two sign records."""

from collections import Counter
from fractions import Fraction
from itertools import product
import json

from . import law, panels, reader, response, trial


TRIPLES = tuple(product((-1, 1), repeat=3))


def test_single_leg_derivatives():
    near = law.network.levels()[0][0].across.tolist()
    assert near[4] == [2, 12, 3]
    for group, source, target, wanted in zip(
            panels.groups(20), (2, 3), response.CONTACTS, (1, -1), strict=True):
        assert {2, 3} & set(group) == {source}
        slopes = {}
        for h, row in enumerate(near):
            if h in group:
                continue
            for k, j in enumerate(row):
                if j in group:
                    continue
                left, right = row[(k+1) % 3], row[k-1]
                # Enumerate both sending triples, using the changed bit
                # as the score derivative whenever a sender receives it.
                values = []
                for a, b in product(TRIPLES, repeat=2):
                    pair = (reader.permute(a)[near[left].index(h)],
                            reader.permute(b)[near[right].index(h)])
                    weight = {left: a, right: b}.get(source, (0, 0, 0))[near[source].index(4)]
                    values.append(-weight * (pair == (-1, 1)))
                slopes[left, right, h] = Fraction(sum(values), len(values))
        assert len(slopes) == 6
        assert {k: v for k, v in slopes.items() if v} == {target: Fraction(wanted, 8)}


def test_exact_erasure_given_source_pair():
    near = law.network.levels()[0][0].across.tolist()
    a, b = map(set, panels.groups(20))
    assert near[3] == [4, 10, 1] and {10, 1, 2, 12} <= a
    assert {3, *near[2]} <= b
    # Compare local records for a fair reference, without assuming
    # either the reflection condition or the missing bit probability.
    fibres = Counter()
    for u, v, w in product(TRIPLES, repeat=3):
        x, z = u[near[2].index(4)], v[0]
        to4 = reader.permute(u)[near[2].index(4)]
        to4b = reader.permute(w)[near[12].index(4)]
        send = reader.permute(v)
        back = reader.permute((to4, to4b, send[0]))
        visible = u, w, send[1:], back[:2]
        fibres[visible, x, z] += 1
        assert reader.permute(reader.permute(u), inverse=True)[near[2].index(4)] == x
    counts = Counter()
    for (visible, x, z), n in fibres.items():
        other = fibres[visible, x, -z]
        assert other in (0, n)
        counts[x, z, bool(other)] += n
    for x, z in product((-1, 1), repeat=2):
        assert (counts[x, z, True], counts[x, z, False]) == (16, 112)


def test_archive_and_derivatives():
    result = json.loads((trial.HERE / "response.json").read_text())
    assert (result["first"], result["count"]) == (response.FIRST, response.COUNT)
    records = result["records"]
    assert sum(row[-1] for row in records) == response.COUNT
    assert len({tuple(row[:-1]) for row in records}) == len(records)
    for x, z, a, i, b, j, count in records:
        assert x in (-1, 1) and z in (-1, 1) and count > 0
        assert 0 <= i <= a <= 6 and 0 <= j <= b <= 6
        assert i in (0, 1) and j in (0, 1)
    for (value, error), expected in zip(response.report(result),
                                        (0.125, 0.125, -0.125, -0.125), strict=True):
        assert abs(value - expected) < error < abs(value)
    data = law.turn.record(0, law.settle(0, response.FIRST))
    assert response.observe(data) in {tuple(row[:-1]) for row in records}
