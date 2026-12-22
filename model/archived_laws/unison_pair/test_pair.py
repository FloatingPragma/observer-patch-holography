"""Exact ticket accounting and small detector fixtures, separate from the full runs."""

from itertools import product
from math import gcd

import numpy as np
import pytest

from ..chime import sphere
from .clocks import lists, score
from .experiment import Bench
from .guide import Link, OffsetGuide, Stored
from .tickets import Store, ports, itinerary, inventory, merge, split, bounce, strike
from .read import analyze
from .weigh import estimate, forecast, mask, validate, substitutions


def test_reversal_by_label_and_cost():
    for a, b in product(range(1, 9), repeat=2):
        store = Store()
        x, y = store.prepare(a, b), store.prepare(a, b)
        beam = store.take(2 * a * a)
        z, out = merge(x, y, beam)
        assert inventory([z], out) == inventory([x, y], beam)
        p, q, ret = split(z, out)
        for s, t in zip(ports([x, y]) + [beam], ports([p, q]) + [ret], strict=True):
            np.testing.assert_array_equal(s, t)
        with pytest.raises(ValueError, match="input"):
            merge(x, y, beam[:-1])
        for order in ["first", "even"]:
            w = itinerary([x, y], order)
            k = sum(row[-1] is not None for row in w)
            d = sum(row[0] for row in w)
            assert len(w) ** 2 == k * k + d * d


def test_mixed_defect_and_unreflectable_input():
    store = Store()
    for a, b, c, d in product(range(1, 5), repeat=4):
        packet = [store.prepare(a, b), store.prepare(c, d)]
        w = itinerary(packet)
        tau = sum(row[-1] is not None for row in w)
        x = sum(row[0] for row in w)
        assert len(w) ** 2 - x * x - tau * tau == 4 * (a * d - b * c) ** 2
    unsupported = [store.prepare(a, b) for a, b in [(2, 1), (2, 0), (0, 1)]]
    with pytest.raises(ValueError, match="mirror"):
        bounce(unsupported, store.take(16))


def test_link_divisibility():
    for a in range(2, 8):
        for b in range(1, a):
            packet = [Store().prepare(a, b)]
            e, p, c = a * a + b * b, a * a - b * b, 2 * a * b
            minimum = p // gcd(e, p, c)
            for width in range(1, 2 * minimum + 1):
                link = Link(width, packet)
                count = 0
                while link.advanced == 0:
                    link.advance()
                    count += 1
                assert count == (e * width + p - 1) // p
                assert link.clock == c * count // e
                exact = (p * count, p * link.clock) == (width * e, width * c)
                assert exact == (width % minimum == 0)


def test_energy_prior_cannot_set_the_answer():
    for copies in (2, 4, 6, 8, 10, 12):
        store = Store()
        matter = [store.prepare(1, 1) for _ in range(copies)]
        body, refund, unused = strike(matter, store.take(copies))
        back, pulse, reserve = bounce(body, store.take(64))
        assert not len(unused) and len(reserve) + len(pulse) == 64
        result = estimate(len(pulse), 25, 20, 15)
        assert result == (
            2 * copies,
            5 * copies // 2,
            copies,
            len(refund),
            *map(len, ports(back)[:2]),
        )
    with pytest.raises(ValueError, match="clock"):
        estimate(15, 17, 8, 1)


def fixture(kind, duration):
    # Synthetic admission words isolate the detector. No physical counts use these.
    graph = sphere.adjacency(sphere.sphere(2).tolist())
    device = kind(dict(neighbors=graph))
    words = np.full((len(graph), 3), 40, dtype=np.uint8)
    for i in range(duration):
        words[:] = 52
        words[:, : (i % 4)] = 40
        yield device.act(words)


def test_first_guide_and_false_return():
    lab = np.stack(list(fixture(Bench, 75)))
    result = analyze(lab)
    assert [len(row["events"]) for row in result["radar"]] == [3] * 4
    assert result["material"]["mixed"]["clock"] == [20, 8]
    assert result["material"]["early"]["min_slack"] < 0
    lab[1, 0, 166 + 12] = 1
    with pytest.raises(ValueError, match="false reply"):
        analyze(lab)


def records_of(kind):
    records = {}
    for frame in fixture(kind, 165):
        for col, events in lists(frame[None]).items():
            records.setdefault(col, []).extend(events)
    return records


def test_offset_transfer_and_late_drift():
    saved = records_of(OffsetGuide)
    rows = score(saved, 8)
    assert sum(x["exact"] for x in rows) == 6
    shifted = {
        k: [(h, (r if h == 0 else r * (h + 2) + 111 * h), x) for h, r, x in reversed(v)]
        for k, v in saved.items()
    }
    assert score(shifted, 8) == rows
    for start in range(221, 221 + 48 * 5, 48):
        key = start + 2 * 6 + 4
        ((i, d, x),) = saved[key]
        with pytest.raises(ValueError, match="cross check"):
            score({**saved, key: [(i, d + 1, x)]}, 8)


def test_masked_weighing():
    # Keep events with their display marks, never the aligned row index.
    records = records_of(Stored)
    small = mask(records)
    permitted = set(range(529, 541))
    for i in range(40):
        if i % 4:
            permitted.update((3 + 12 * i, 5 + 12 * i, 7 + 12 * i))
            assert len(small[5 + 12 * i]) == 1
    assert set(small) == permitted
    answers = forecast(small)
    assert [None if x is None else x[4] for x in answers] == [None, 4, 8, 12] * 10
    validate(records, answers)
    assert substitutions(records, answers) == 30
    changed = records.copy()
    k = 1 + 12 + 8
    ((h, d, x),) = changed[k]
    changed[k] = [(h, d, x + 1)]
    with pytest.raises(ValueError, match="terminal"):
        validate(changed, answers)
