"""An external measurement of a common phase at isolated contacts."""

import json
from itertools import product
from math import fsum, log

import pytest

from . import alignment, law, phase, reader, trial
from ..janus_turn.reader import dot


def test_disjoint_circuits_and_listeners():
    near = law.network.levels()[1][0].across.tolist()
    base = phase.prepared(near, 0)
    assert len(base) == len({k//3 for k in base}) == 70
    ends = set(sum(phase.PAIRS, ()))
    assert len(ends) == 16
    listeners = [{j for _, pair in phase.channels(near, side) for j, _ in pair}
                 for side in range(2)]
    assert [len(row) for row in listeners] == [14, 13]
    assert listeners[0].isdisjoint(listeners[1])
    assert ends.isdisjoint(listeners[0] | listeners[1])
    for h, j in phase.PAIRS:
        assert set(near[h]) & ends == {j} and set(near[j]) & ends == {h}


def test_one_direction_likelihood():
    for p, q in product(range(12), repeat=2):
        for m in (-0.5, 0, 0.5):
            direct = [((1+m)*(1+dot(a, p))+(1-m)*(1+dot(a, q)))/24 for a in range(12)]
            assert fsum(direct) == pytest.approx(1)
            for a, pr in enumerate(direct):
                if not pr:
                    with pytest.raises(ValueError):
                        phase.contrast(p, q, a)
                    continue
                neutral = (2+dot(a, p)+dot(a, q))/24
                assert neutral*(1+m*phase.contrast(p, q, a)) == pytest.approx(pr)


def test_twin_sign_isolation_and_route_means():
    near = law.network.levels()[1][0].across.tolist()
    ends = set(sum(phase.PAIRS, ()))
    outside = sorted(set(range(80))-ends)
    edges = reader.wiring(near)
    for case in range(4):
        marks = phase.prepared(near, case)
        data = law.turn.record(1, law.settle(1, phase.FIRST, negatives=marks))
        phase.audit(data, marks)
        books = data["books"]
        seen = alignment.fragment(books, edges, outside, 12)
        if not case:
            base = seen
        assert seen == base
        for side in (0, 1):
            for (k, ports), pair in zip(phase.channels(near, side), phase.PAIRS, strict=True):
                h = pair[side]
                records = {j: books[j] for j, _ in ports}
                for r in phase.ENTRIES:
                    entering = alignment.received(books[h], edges[h], r-1)
                    assert phase.prediction(case, side, r) == reader.turn.MAJORITY + reader.BIAS*entering[k]
                    p, q, a = phase.exterior(k, ports, records, r)
                    m = list(reader.turn.inputs(near, h, books[h][r][1]))
                    first = list(reader.turn.first_pages(near, books, h, r))
                    assert (p, q, a) == (m[k-1], m[(k+1) % 3], first[k])


def test_forecast_decisions():
    data = json.loads((trial.HERE / "phase.json").read_text())
    assert [row["case"] for row in data] == list(range(4))
    assert len({row["digest"] for row in data}) == 4
    for row in data:
        assert (row["first"], row["count"]) == (phase.FIRST, phase.COUNT)
        assert len(row["scores"]) == 2
        for side, scores in enumerate(row["scores"]):
            assert len(scores) == len(phase.ENTRIES)
            for entry, values in zip(phase.ENTRIES, scores, strict=True):
                means = [phase.prediction(i, side, entry) for i in range(4)]
                assert len(set(zip(means, values, strict=True))) == 2
            totals = tuple(map(fsum, zip(*scores, strict=True)))
            assert len(totals) == 4
            best = totals[row["case"]]
            assert min(best-v for i, v in enumerate(totals) if i != row["case"]) > log(480)
