"""Frozen comparisons and simultaneous controls on the six received preparations."""

import json

import numpy as np

from ..pair_guide import source
from ..port_motion import handover, handover_plan, ports, release, replay
from . import experiment, forecast


def test_exchange_and_the_receiver(monkeypatch):
    expected = forecast.predict()
    target = handover_plan.predict_delivery()

    def forbidden(*args, **kwargs):
        raise AssertionError("A projected spin or price selector entered the detector")

    monkeypatch.setattr(ports, "selection", forbidden)
    monkeypatch.setattr(source, "Pair", forbidden)
    monkeypatch.setattr(source, "create", forbidden)
    monkeypatch.setattr(source, "rotate", forbidden)
    monkeypatch.setattr(release, "generator", forbidden)
    result = experiment.run()
    json.dumps(result, allow_nan=False)
    assert result["feeds"] == dict(words=15, moves=120, price=573, holders=60)
    n, err = result["trials"], result["error"]
    assert n == 2**32 and err == handover.ERROR
    for r, prediction in zip(result["rows"], expected["loads"], strict=True):
        assert (r["load"], r["side"]) == (prediction["load"], prediction["side"])
        assert len(r["inputs"]) == 2
        for counts in r["inputs"]:
            assert sum(counts) == n
            assert len(counts) == handover_plan.ROUNDS+1
            keep = counts[-1]/n
            assert replay.intersects([keep-err, keep+err], prediction["keep"])
        assert .00022 < r["both"] < .00088
        assert r["filter"]["success"]**2 == r["both"]
        p = r["payment"]
        assert abs(sum(p["levels"])-1) < 1e-12
        assert p["loaded"] == -p["tip_supply"] == -p["unload"] == p["restore"]
        assert .078 < p["loaded"] < .079
        assert p["echo_start"] == -p["echo_end"]
        for key, predicted in (("ordinary", "difference"), ("repeated", "repeated")):
            outcomes = np.array(r[key])
            assert outcomes.shape == (12, 2)
            assert np.all(outcomes.sum(axis=1) == n)
            assert np.max(abs(outcomes[:, 1]/n-expected[predicted])) <= expected["error"]+err
        assert abs(r["marked"]/n-.5) < err
        assert 1-target["tail"] <= r["difference"] <= 1+1e-12
        assert abs(r["difference"]*r["work"]-r["difference_price"]) < 1e-11
        assert -1e-12 < r["sum_price"] < 1e-11
        assert r["no_echo"] > 1.48
        assert .82446 < r["marked_work"] < .82448
        for name in ("delay", "meter"):
            lo, hi = r[name]["price"]
            assert lo < r["work"] < hi
            assert replay.intersects([lo, hi], expected["price"])
        plus, minus, fail = np.array(r["order"])/n
        assert plus+minus+fail == 1
        assert plus <= err+target["dark"]
        assert replay.intersects([minus-err, minus+err], target["order"])
        assert replay.intersects(r["flight"]["far"], expected["far"])
        q = 3*(2*r["side"]-1)
        lo, hi = r["flight"]["per_excess"]
        assert lo < q < hi
