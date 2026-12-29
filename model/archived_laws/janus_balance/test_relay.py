"""A matched event needs both an outbound pulse and a real delivery."""

from itertools import combinations
import json
from pathlib import Path

import pytest

from . import fringe, relay
from .exact import Q

TARGETS = (
    ((0, 1, 1, 2), (1, 2, 2, 3), (2, 3, 3, 4)),
    ((0, 1, 1, 2), (1, 2, 3, 4), (2, 3, 4, 5)),
    ((0, 1, 1, 2), (1, 2, 2, 3), (2, 4, 4, 4)),
)


def test_controlled_marks_and_delivery_order():
    for arm in range(3):
        for send in ((), (0, 2), relay.SEND):
            books = relay.settle(101, arm, 1, 0, send)
            assert all(books == relay.settle(101, arm, 1, i, send) for i in [1, 2])
            relay.replay(101, arm, 1, books, send)
            for a, b in relay.PAIRS:
                assert len(relay.readings(books, a, b)) == len(send)


def test_detection_ambiguity():
    vectors = [relay.means(i) for i in range(6)]
    for x, y in combinations(vectors, 2):
        assert max(abs(u - v) for u, v in zip(x, y, strict=True)) > 2 * relay.EPS
    assert relay.possibilities(0, 0) == []
    for x, y in combinations(vectors, 2):
        mixed = [0.99 * u + 0.01 * v for u, v in zip(x, y, strict=True)]
        assert all(abs(z - u) < relay.EPS for z, u in zip(mixed, x, strict=True))


def test_delay_and_affine_transfer():
    report = relay.survey()
    assert report == json.loads(
        Path(__file__).with_name("relay.json").read_text(encoding="utf-8")
    )
    for arm in range(3):
        two = report["blocks"][2 * arm : 2 * arm + 2]
        estimates = relay.recover(*(r["sums"] for r in two))
        assert estimates == [[[n] for n in row] for row in TARGETS[arm]]
        a, b, c = [[v[0] for v in row] for row in estimates]
        # Fit only the first two send and receive readings.
        scale, span = b[1] - a[1], b[0] - a[0]
        assert scale > 0 and span > 0
        assert ((c[0] - a[0]) * scale == (c[1] - a[1]) * span) == (arm != 2)
        if arm != 2:
            for launch, arrival, reply, back in (a, b, c):
                assert scale * (back - launch) - span * (reply - arrival) == 2 * scale


@pytest.mark.parametrize("arm", range(3))
def test_independent_compensated_readings(arm):
    data = json.loads(
        Path(__file__).with_name("offsets.json").read_text(encoding="utf-8")
    )
    actual = [relay.block(arm, i, double=True) for i in range(6)]
    assert actual == data["blocks"][6 * arm : 6 * arm + 6]
    c = Q(-3) / 5
    gap = min((1 - fringe.cosine(c, 2 * k)) / 2 for k in range(1, 6))
    assert gap == Q(1936) / 15625
    assert (1 - (0.05 / 36) ** (1 / relay.N)) / fringe.real(gap) < 0.03312
    for i, events in enumerate(TARGETS[arm]):
        for j, n in enumerate(events):
            assert [r["offset"] for r in actual if r["sums"][i][j] == relay.N] == [n]
