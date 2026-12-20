"""Receipt checks, independent blinded replay, expansion and injected clock controls."""

import json

import numpy as np
from flint import ctx

from ... import trace
from .. import ambiguity as am
from . import inverse, runs, third_runs, transfer


def test_reports():
    a = inverse.report()
    b = transfer.report()
    for name, result in (("inverse", a), ("transfer", b)):
        assert result == json.loads((runs.HERE / (name + ".json")).read_bytes())
    assert a["rival"][0] > 0.457 > a["settings"][1]["fourth"][1]
    assert b["two_setting_rival"]["contraction_upper"] < 0.000083
    assert b["two_setting_rival"]["components"][2][1] < 0.303
    assert sum(row["seals"] for row in a["receipts"] + b["receipts"]) == 4320
    for lo, hi in a["cover"]["increments"]:
        assert 0.998 < lo < 1 < hi < 1.002
    for lo, hi in b["cover"]["terminal"] + b["cover"]["common"]:
        assert 0.99956 < lo < 1 < hi < 1.00034
    for lo, hi in [a["cover"]["total"]] + b["cover"]["total"]:
        assert 2.99978 < lo < 3 < hi < 3.00023


def test_actual_detector_inputs():
    # Match a sign-blind five-component replay against every recorded binary outcome.
    for module in (runs, third_runs):
        for test in (False, True):
            book, _ = module.TEST if test else module.TRAIN
            fields = json.loads(book.read_bytes())["cases"]
            for (name, _, j, k), (key, (i, t, h)) in zip(
                module.cases(test), module.load(test), strict=True
            ):
                assert key == name
                p = trace.probabilities((i, t, np.zeros_like(h)), j, origin=3)[2, 5]
                assert (fields[name]["uniform"] < p) == (h[2, 5] > 0)


def test_analytic_controls():
    with ctx.workprec(160):
        paths, _, _ = transfer.infer()
        terms, freq = inverse.expansion(paths[:2])
        x = [am.arb(t) for t in ("0.95", "1.09", "0.92")]
        targets, J = inverse.value(terms, freq, x)
        for s in (0, 1):
            z, M, _ = am.evaluate(paths[s], x)
            assert targets[s].overlaps(z)
            for i in (0, 1):
                for j in range(3):
                    assert J[2 * s + i, j].overlaps(M[i, j])

        def check(t, band):
            assert band[0] <= float(t) <= band[1]

        def check_box(r, first, actual):
            for t, band in zip(actual, r[first], strict=True):
                check(t, band)
            assert r[first][0][1] < 1

        r = inverse.cover(paths[:2], targets, depth=11)
        check_box(r, "increments", x)
        check(sum(x), r["total"])
        assert r["total"][1] < 3
        last = [x[2], am.arb("0.97"), am.arb("1.05")]
        targets = [
            am.evaluate(op, [*x[:2], t])[0] for op, t in zip(paths, last, strict=True)
        ]
        r = transfer.cover(paths, targets, depth=11)
        check_box(r, "common", x[:2])
        check_box(r, "terminal", last)
        for t, band in zip(last, r["total"], strict=True):
            check(sum(x[:2]) + t, band)
