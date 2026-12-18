"""No prior decision on the unobserved positive colours or on the exchange convention."""

from itertools import combinations
import json

from flint import arb, ctx
import numpy as np
import pytest

from . import amplitude as a, reader, replay


def separated(first, second):
    # A finite set of linear functionals on the eight conditional settings.
    # Prove a separating direction for the whole interval at once.
    probes = [[(j, 1)] for j in range(8)]
    probes += [[(i, 1), (j, -1)] for i, j in combinations(range(8), 2)]
    probes += [[(0, 1), (1, -1), (4, -1)]]
    for terms in probes:
        def score(p):
            return sum(p[j] * sign for j, sign in terms) / len(terms)
        if all(score(p) - score(r) > arb("0.006") for p in first for r in second):
            return True
        if all(score(r) - score(p) > arb("0.006") for p in first for r in second):
            return True
    return False


def test_all_colour_mixtures():
    with ctx.workprec(144):
        for q, f, odd in a.sectors():
            if odd:
                continue
            def settings(law):
                parameters = (False, True) if q.count(1) == 2 else (False,)
                return [a.continuations(q, f, state, law, False) for state in parameters]
            ordinary = settings("ordinary")
            twisted = settings("twisted")
            for x, y in zip(ordinary, twisted, strict=True):
                assert x["passed"] >= arb("0.25")
                p = x["returns"]
                assert a.witness(p) > arb("0.0054")
                assert a.witness(p) > arb("0.0107") * x["passed"]
                assert abs(a.witness(p) + a.witness(y["returns"])) < arb("1e-28")
                assert abs(p[5] - p[7]) < arb("1e-28")
            assert separated([x["returns"] for x in ordinary],
                             [x["returns"] for x in settings("graded")])


def test_later_stations():
    doc = json.loads(replay.OBSERVATIONS.read_bytes())
    n, counts = doc["copies"], doc["counts"]
    assert n == replay.N and len(counts) == 39
    assert sum(map(len, counts)) <= reader.BUDGET
    events = replay.pairs(doc["primary"])
    for i, event in enumerate(events):
        q, fields = replay.report(event)
        for j, model in enumerate(a.MODELS):
            panel = counts[3 * i + j]
            with pytest.raises(ValueError):
                reader.fit(q, fields, panel, n)
            prediction, = reader.fit(q, fields, panel[:9], n)
            assert prediction.model == model
            observed = np.asarray(panel[9:]).reshape(-1, 4)
            assert (reader.outside(prediction, observed, n) < 0).all()
            for u, v in combinations(range(4), 2):
                bad = observed.copy()
                bad[:, [u, v]] = bad[:, [v, u]]
                assert reader.outside(prediction, bad, n).max() > 0
            if model == "ordinary":
                assert a.witness(np.array(panel[1:9]) / n) > 0.032
                assert (prediction.high - prediction.low).max() < 0.00038
            # Open simulator information only after the fit and holdout test.
            actual = replay.expected(event, model)
            assert np.max(abs(panel / np.float64(n) - actual)) < reader.allowance(n)
            distinct = q.count(1) == 2 and len(set(event["word"])) == 3
            assert prediction.minimum_odd <= 0.5 * distinct <= prediction.maximum_odd
