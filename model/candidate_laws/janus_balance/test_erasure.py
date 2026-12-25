"""An erasure concerns a whole detector's distribution, never a hidden sign."""

from itertools import combinations
import json
from pathlib import Path

import pytest

from ..janus import network
from . import decode, erasure, menu, proof
from .exact import Q, ROOT


def test_every_triple_and_every_missing_setting():
    # The twelve inputs span all mixtures. Test the actual joint apparatus too.
    for p in network.ports:
        sharp = tuple(menu.dot(p, q) for q in menu.AXES)
        joint = proof.probabilities(menu.joint(), p)
        for size in (3, 5):
            for keep in combinations(range(6), size):
                a, b = decode.predict({i: sharp[i] for i in keep})
                assert [v for v, _ in a] == list(sharp)
                assert [v for v, _ in b] == joint


def test_two_settings_can_miss_a_real_difference():
    g = ROOT / 5
    for i, j in combinations(range(6), 2):
        k = next(n for n in range(6) if n not in (i, j))
        # Remove from axis k its projection into the span of i and j.
        rows = decode.GRAM
        a = (rows[i][k] - rows[i][j] * rows[j][k]) / (1 - g * g)
        b = (rows[j][k] - rows[i][j] * rows[i][k]) / (1 - g * g)
        v = [
            (rows[k][s] - a * rows[i][s] - b * rows[j][s]) / (1 + abs(a) + abs(b))
            for s in range(6)
        ]
        assert v[i] == v[j] == 0 and v[k] > 0
        assert sum(x != 0 for x in v) == 4


def test_uniform_poles_hide_a_difference():
    for k in range(6):
        axes = menu.AXES
        # The two mixtures use opposite orientations at each axis.
        signed = [
            Q(3) / 8 if j == k else -Q(network.side(axes[j], axes[k])) / 8
            for j in range(6)
        ]
        assert sum(map(abs, signed)) == 1
        for i, q in enumerate(axes):
            total = Q()
            for u in network.ports:
                total += sum(
                    x * network.side(p, u) * network.side(q, u) / 12
                    for p, x in zip(axes, signed, strict=True)
                )
            assert total == (Q(1) / 6 if i == k else 0)


@pytest.mark.parametrize("high", [False, True])
def test_erasure_books(high):
    seen = erasure.survey(high)
    path = Path(__file__).with_name("strong.json" if high else "erasure.json")
    assert seen == json.loads(path.read_text(encoding="utf-8"))
    blocks = seen["blocks"]
    totals = [[r["counts"] for r in blocks[s : s + 7]] for s in (0, 7)]
    result = decode.evaluate(totals)
    for batch in result["correct"]:
        for size in ("3", "5"):
            assert batch[size]["rejected_groups"] == 0
    assert result["untouched"] == [list(range(6))] * 2
    assert result["damaged"] == [[0], list(range(6)) if high else [0]]
    assert result["changed"]["3"]["rejected_groups"] == (20 if high else 0)
    assert result["changed"]["5"]["rejected_groups"] == (6 if high else 0)
