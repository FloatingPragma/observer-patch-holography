"""Recompute all angular scores, ranks and scale intervals from delivered summaries."""

from hashlib import sha256
import json
from math import erfc, sqrt

import numpy as np
import pytest

from . import audit_moment, moment, rank, scale
from .survey import HERE, SEEDS, load


def compare(actual, ref):
    if isinstance(ref, dict):
        assert actual.keys() == ref.keys()
        for key in ref:
            compare(actual[key], ref[key])
    elif isinstance(ref, list):
        for a, b in zip(actual, ref, strict=True):
            compare(a, b)
    elif isinstance(ref, float):
        assert actual == pytest.approx(ref, abs=1e-9, rel=1e-9)
    else:
        assert actual == ref


@pytest.mark.parametrize("seed", SEEDS)
def test_scores(seed):
    report = json.loads((HERE / "moment.json").read_bytes())
    assert report["plan"] == sha256((HERE / "MOMENT_PLAN.md").read_bytes()).hexdigest()
    raw = (HERE / "survey.json").read_bytes()
    assert report["survey"] == sha256(raw).hexdigest()
    expected = report["histories"][seed]
    assert expected["manifest"] == json.loads(raw)["histories"][seed]["manifest"]
    basis, cov, y = moment.archived(seed)
    parent, q, _ = load(seed)
    assert np.all(q.sum(axis=1) == 0)
    np.testing.assert_allclose(cov[:3, 3:], 0, atol=1e-10)
    measured = moment.scores(seed, basis, cov, y)
    compare(measured, {k: v for k, v in expected.items() if k in measured})
    whole, pair = moment.split(q, parent)
    for name in audit_moment.DESIGNS:
        row = measured[name]
        assert row["residual_tail"] > report["alpha"]
        assert row["interval"][0] < 1 < row["interval"][1]
        assert (row["rank_tail"] < report["alpha"]) == (
            name == "all1" or (name == "all2" and seed != "818010")
        )
        band = slice(3, None) if name.endswith("2") else slice(3)
        points = basis[:, band]
        rows = whole if name.startswith("all") else pair
        signal = y[rows, band]
        noise = cov[band, band]
        # Independent SVD and generalized eigenvalue calculation.
        other = None
        if name in ("plus", "minus"):
            sign = 1 if name == "plus" else -1
            own = sign * points[(q[rows] == sign).argmax(1)]
            other = -sign * points[(q[rows] == -sign).argmax(1)]
        else:
            own = q[rows] @ points
        check = audit_moment.estimate(signal, noise, own, other)
        compare(check, {k: row[k] for k in check})
        # A constant meter background drops out. Projecting away a detector
        # direction must give a null, even with the same recorded tracks.
        missing = signal + np.arange(points.shape[1])
        missing[:, -1] = 0
        control = moment.contrast(own, missing, noise, other)
        assert control["rank_tail"] > 0.999999
        assert not moment.contrast(own, signal + 1, noise, other).get("deficient")
        compare(moment.contrast(own, signal + 1, noise, other), row)


def test_rank_followup():
    data = json.loads((HERE / "rank.json").read_bytes())
    compare(rank.run(), data)
    scores = json.loads((HERE / "moment.json").read_bytes())["histories"]
    for seed, r in data["histories"].items():
        for name in audit_moment.DESIGNS:
            t = min(scores[seed][name]["singular"])
            assert r[name] == pytest.approx(erfc(sqrt(t / 2)), rel=1e-10, abs=0)
            assert (r[name] < data["cutoff"]) == (
                name.startswith("all") or (name == "pair1" and seed == "1020040")
            )
            assert (r[name] < data["sensitivity"]) == name.startswith("all")


def test_scale():
    report = json.loads((HERE / "scale.json").read_bytes())
    compare(scale.run(), report)
    for history in report["histories"].values():
        for v in history.values():
            low, high = v["ratio"]
            assert low < 1 and (high is None or high > 1)
            for block in ("early", "late"):
                for g in v[block]:
                    assert g["interval"][0] < 1 < g["interval"][1]


def test_unresolved_denominator_and_brightness():
    def g(a, b):
        return {"interval": [a, b]}

    unit = [g(1, 1)] * 2
    assert scale.interval(unit, [g(3, 3), g(6, 6)]) == [2, 2]
    assert scale.interval(unit, [g(-1, 1), g(1, 2)]) == [1, None]
    assert scale.interval(unit, [g(1, 2), g(-1, 1)]) == [0, 1]
    assert scale.interval(unit, [g(1, 2), g(-2, -1)]) == []
    with pytest.raises(ValueError):
        scale.gain(np.zeros((10, 3)), np.ones((10, 3)), np.eye(3))
