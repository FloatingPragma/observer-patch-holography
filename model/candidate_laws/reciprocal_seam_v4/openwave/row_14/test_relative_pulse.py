"""Check the sign, causal window and per-attempt pulse readings."""

import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import relative_pulse as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay_and_direct_pulse(monkeypatch):
    # Cross-check the sector sum on the signed launch. Evaluate each shifted
    # electric price directly, and sum the coherent outcomes before scoring.
    original = m.experiment
    calls = []

    def compare(run, x, field, rows, weights):
        out = original(run, x, field, rows, weights)
        if not calls:
            delta = (field[:, None] + np.array([-1, 1])) ** 2 - field[:, None] ** 2
            y = x[:, :, None] * np.exp(-1j * delta[:, None, :] / 108)
            run(y, 12)
            for i, sign in enumerate(("minus", "plus")):
                prob = (abs(y[rows, :, i]) ** 2).sum(1)
                check(m.observe(prob, weights), out["64"][sign])
        calls.append(True)
        return out

    monkeypatch.setattr(m, "experiment", compare)
    check(m.read(), DATA)
    assert len(calls) == 3


def test_reach_and_unchanged_success():
    # The central shift commutes with all visits except one on its own cut.
    layers = DATA["layers"]
    reach = set()
    first = {}
    for t in range(53, 67):
        active = layers[(t - 1) % 4]
        for j in active:
            if j == 5 or j in reach or j + 1 in reach:
                first.setdefault(j, t)
                reach.update((j, j + 1))
    assert [first[j] for j in range(5, 10)] == [56, 59, 62, 65, 66]
    data = m.e.m.sector(12)[0]
    selected = m.r.a.layouts(data, 1).ravel()
    last = data[0][:, -2:]
    point = (np.sort(last, axis=1) == [0, 5]).all(1)
    np.testing.assert_array_equal(np.flatnonzero(point), np.sort(selected))
    # In the pulsed count all local price differences are unchanged.
    for k in layers[0]:
        _, _, swap = m.e.m.release.block(k, m.e.m.RATE, *data)
        np.testing.assert_array_equal(data[3][swap, 5], data[3][:, 5])


def test_attribution():
    for key, direction in (("signed", 1), ("split_at_40", -1), ("split_at_0", -1)):
        for stop, s in DATA[key].items():
            for row in s.values():
                assert abs(sum(row["like"]) - 15 * row["pass_rate"]) < 1e-13
                assert abs(sum(row["unlike"]) - 6 * row["pass_rate"]) < 1e-13
                if stop == "52":
                    check(row, s["off"])
                if stop != "66":
                    assert abs(row["pass_rate"] - s["off"]["pass_rate"]) < 1e-13

            def delta(metric):
                return direction * (s["plus"][metric] - s["minus"][metric])

            if stop in ("56", "64"):
                assert delta("radius_gap") > 0.000028
                assert delta("broad_excess") > 0.000011
            if stop == "66":
                assert delta("pass_rate") > 0.000014
        if key == "signed":
            s = DATA[key]["64"]
            assert 0.002608 < delta("radius_gap") < 0.002609
            assert 0.000380 < delta("broad_excess") < 0.000381
            s = DATA[key]["66"]
            assert 0.000132 < delta("pass_rate") < 0.000133
