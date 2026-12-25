"""Check the closed action against every private outlet and the delivered signs."""

from itertools import product
import json
from math import log, sqrt
from pathlib import Path

from ..janus import network
from ..janus_balance.exact import Q
from . import certificate, law, loops, loop_trial


def receipt(name):
    return json.loads(
        Path(__file__).with_name(name + ".json").read_text(encoding="utf-8")
    )


def test_shortest_and_frequencies():
    rows = loops.certificate()
    assert rows == receipt("loops")
    for (a, b, d), prime, s in zip(rows["cosines"], (29, 41), (372, 79), strict=True):
        assert (4 * a) % d != 0
        assert (a * a + 5 * b * b - d * d) ** 2 - 20 * a * a * b * b == prime * s * s


def test_exact_switch_on_each_closed_path():
    for path, p in product((loops.SHORT, loops.LONG), network.ports):
        for word in (path, path[::-1]):
            tag = p
            y = law.axis(p)
            prob = Q(1)
            for i in word:
                prob *= certificate.branches(tag, y, i, law.G)[0]
                y = law.update(y, i, 1)
                tag = i
            assert prob == Q(1) / (5 ** (len(word) // 2))
            assert loops.transform(p, word) == (Q(1), y)
            opposite = tuple(network.opp[k] for k in word)
            assert loops.transform(p, opposite) == (Q(1), y)
            assert loops.transform(p, word + opposite[::-1]) == (Q(1), law.axis(p))


def test_order_independence():
    digests = set()
    for order in range(3):
        books = loop_trial.settle(14228000, order)
        loop_trial.replay(14228000, books)
        digests.add(loop_trial.digest(books))
    assert len(digests) == 1


def test_screen_observations():
    got = loop_trial.survey()
    assert got == receipt("loop_trial")
    exact = receipt("loops")
    limits = []
    for arm in ("forward", "reverse"):
        table = got[arm]
        n = sum(pair[0] for pair in table)
        v = sum(pair[1] for pair in table)
        k = table[0][0] + table[-1][0]
        u = table[0][1] + table[-1][1]
        assert n == 20480 and len(table) == 64
        assert all(abs(z) <= x and (x - z) % 2 == 0 for x, z in table)
        for (a, b, d), measured, total, width in zip(
            exact[arm], (k / n, u / k, v / n), (n, k, n), (1, 2, 2), strict=True
        ):
            assert abs((a + b * sqrt(5)) / d - measured) <= width * sqrt(
                log(240) / (2 * total)
            )
        radius = sqrt(2 * log(240) / k)
        limits.append((u / k - radius, u / k + radius))
    assert limits[0][1] < limits[1][0]
