"""Audit the native question, the local update and the held-out readers."""

from collections import Counter
from itertools import product
from pathlib import Path
from random import Random
import json

import pytest

from ..janus import law as janus, network as net
from . import audit, law, oblique, readers, release


@pytest.mark.parametrize("level", [0, 1])
@pytest.mark.parametrize("order", [0, 1, 2])
def test_ready_choices_against_full_scan(level, order):
    near = net.levels()[level][0].across.tolist()
    sizes = [0]*len(near)
    trace = []

    def write(h, t, old, heard, neighbours):
        if t == 0:
            trace.append((h, t))
            sizes[h] = 1
        return h, t

    def receive(level, j, h, report):
        # A step always receives the prior reply before any forwarded copies.
        # This records even the final receipt, which makes no call to write.
        if report[1]+1 == sizes[h]:
            trace.append((h, sizes[h]))
            sizes[h] += 1
        return report

    books = law.settle_pages(level, order, write, receive)
    pages = 7 if level == 0 else 13
    assert sizes == list(map(len, books)) == [pages] * len(near)
    count = [0]*len(near)
    chooser = Random(967)
    for home, t in trace:
        ready = [
            h for h, row in enumerate(near)
            if count[h] < sizes[h] and all(count[h] <= count[j] for j in row)
        ]
        if order == 2:
            expected = chooser.choice(ready)
        else:
            expected = ready[0] if order == 0 else ready[-1]
        assert (home, t) == (expected, count[expected])
        count[home] += 1
    assert count == sizes


def test_invalid_request():
    with pytest.raises(ValueError, match="twelve ports"):
        law.instruction(1, 0, 0, 12)


def test_baseline():
    opening = janus.opening(20, 321)
    p, requests = opening[0]
    flipped = ((net.opp[p], requests), *opening[1:])
    for order in range(3):
        pages, _, path, _ = janus.run(0, opening, order)
        second, _, _, _ = janus.run(0, flipped, order)
        changed = {h for (h, j), page in pages.items() if second[h, j] != page}
        assert changed == {0}
        if order == 1:
            assert path.index(1, path.index(1) + 1) < path.index(0)


def test_weighted_signs_and_reversal():
    for p, q in product(net.ports, repeat=2):
        a, b = Counter(), Counter()
        for u in net.ports:
            x, y = janus.reports(p, q, u)
            x2, y2 = janus.reports(p, net.opp[q], u)
            assert x2 == x and y2 == -y
            assert net.pole(q, x * y) == net.pole(net.opp[q], x2 * y2)
            i, j = janus.weight(q, u)
            a[x, x * y] += i
            b[x, x * y] += j
        for x, w in product((-1, 1), repeat=2):
            s = w * net.side(p, q)
            expected = (10 + 10 * s, 0) if janus.aligned(p, q) else (10, 2 * s)
            assert (a[x, w], b[x, w]) == expected


def reply(peer, q, x, w):
    return law.Reply(peer, janus.Page(x, q, x * w, w))


def test_opposite_inputs():
    for p, q in product(net.ports, repeat=2):
        for w, v in product((-1, 1), repeat=2):
            a, b = net.pole(p, w), net.pole(q, v)
            moved = 0
            for x, y in product((-1, 1), repeat=2):
                first = reply(1, p, x, w)
                other = reply(0, q, y, v)
                assert law.retain(0, first, other, False) == a
                assert law.retain(0, first, other._replace(peer=2), True) == a
                pair = (
                    law.retain(0, first, other, True),
                    law.retain(1, other, first, True),
                )
                assert pair in ((a, b), (b, a))
                moved += pair != (a, b)
            assert moved == 2 * int(net.opp[a] == b)


@pytest.mark.parametrize("level,end", [(0, 5), (1, 11)])
def test_orders_and_audit(level, end):
    n = net.levels()[level][0].n_homes
    initial = [h % 12 for h in range(n)]

    def question(h, r):
        return None if r % 2 else (h + r) % 12

    a = law.settle(level, 7, initial, question)
    assert audit.independent(level, 7, initial, question, a) == end
    for order in (1, 2):
        assert a == law.settle(level, 7, initial, question, order=order)
    assert a[0][-1].reply is None
    assert a[0][-1].received and not a[0][-1].new
    for invalid in (dict(tick=0), dict(reply=None), dict(new=()), dict(received=())):
        bad = (a[0][0], a[0][1]._replace(**invalid), *a[0][2:])
        with pytest.raises(ValueError):
            audit.independent(level, 7, initial, question, (bad, *a[1:]))


def test_marginal_transition():
    near = net.levels()[0][0].across.tolist()
    choices = lambda h: list(product(near[h], (-1, 1)))
    i, j = 0, near[0][0]
    for a, b in product([None, *choices(i)], [None, *choices(j)]):
        panel = {k: v for k, v in ((i, a), (j, b)) if v is not None}
        pairs = list(product([a] if a else choices(i), [b] if b else choices(j)))
        count = sum(r == j and s == i and x != y for (r, x), (s, y) in pairs)
        assert count * 18 == len(pairs) * readers.rate(i, j, panel)
    assert readers.forecast([{}] * 5, near, 0) == oblique.transport(near, 0, 5)


def test_tied_destination(monkeypatch):
    # Two allowed tapes differing only in pole sign at the source's tenth
    # question after launch. This tests support, with no frequency claim.
    near = net.levels()[1][0].across.tolist()
    i, j = 0, near[0][0]
    opening = [net.opp[0]] + [0] * 79
    assert i in readers.PANEL and j not in readers.PANEL

    def question(h, r):
        return 0

    def tape(seed, h, r, q):
        # Keep every x positive until the last proposal. The opening
        # at home 0 has the opposite orientation.
        u = opening[h]
        if seed and h == i and r == 10:
            u = net.opp[u]
        return near[h].index(i) if h == j else 0, q, u

    monkeypatch.setattr(law, "instruction", tape)
    runs = [law.settle(1, seed, opening, question) for seed in range(2)]
    assert [release.read(r)[-1] for r in runs] == [(i,), (j,)]
    views = [[readers.visible(h, b) for h, b in enumerate(r)] for r in runs]
    changed = {h for h in range(80) if views[0][h] != views[1][h]}
    assert changed == {i, *near[i]}
    assert changed.intersection(readers.PANEL) == {i}
    for v in views:
        few, many = readers.owners(near)
        assert readers.predict(v, few) == readers.predict(v, many)
    assert readers.vote([1, -1, -1]) == -1
    with pytest.raises(ValueError):
        readers.vote([1, 2, 3])


@pytest.mark.parametrize("module", [release, oblique])
def test_receipt(module):
    path = Path(module.__file__).with_suffix(".json")
    if json.loads(path.read_text(encoding="utf-8")) != module.survey():
        pytest.fail(f"Replay differs from {path.name}")
