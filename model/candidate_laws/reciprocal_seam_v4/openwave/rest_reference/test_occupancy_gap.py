"""Forward replay of the raw readings, independent of the price inversion."""

import json

import numpy as np
from scipy.linalg import expm

from . import occupancy_gap as og
from ... import dynamics


def test_forward_counts():
    record = json.loads(og.OUT.read_bytes())
    data = record["input"]
    assert record["pins"] == og.PINS and data["copies"] == 2**44
    assert len(data["rows"]) == 16
    for question in data["rows"]:
        f = question["f"]
        i, j, k, last = question["holders"]
        assert k == question["receiver"]
        sector = dynamics.Sector(
            [(j, k), (i, j), (k, last)], {i: 5, j: 5, k: 0, last: 0}, [f, 0, 0]
        )
        terminal = sector.words.index(
            tuple(5 if name in (k, last) else 0 for name in sector.owners)
        )
        screen = f / 18 if question["kind"] == "screened" else 0
        exact = np.array([(2 * f + 3) / 36, 1 / 12, 0.5 + f / 9 - screen])
        lo, hi = question["prices"]
        assert np.all(lo <= exact) and np.all(exact <= hi)
        gates = []
        for layer in sector.layers:
            h = sector._generator(layer)
            h[terminal, terminal] -= screen
            gates.append(expm(-1j * h))
        v = sector.launch()
        mask = [w[sector.owners.index(k)] == 5 for w in sector.words]
        for t, hits in enumerate(question["hits"]):
            v = gates[t % 2] @ v
            assert (
                abs(np.linalg.norm(v[mask]) ** 2 - hits / data["copies"])
                < record["allowance"]
            )


def test_prediction_and_swapped_settings():
    record = json.loads(og.OUT.read_bytes())
    fresh = og.report(record["input"])
    profiles = json.loads(og.eg.sg.OUT.read_bytes())["profiles"]
    for panel, saved in zip(fresh["results"], record["results"], strict=True):
        np.testing.assert_allclose(
            panel["maximum_fraction"], saved["maximum_fraction"], rtol=0, atol=1e-7
        )
        for trial in panel["forecasts"]:
            assert trial["matches"]
            wrong = 0 if trial["f"] in (-1, -2) else -1
            for key in ("kappa", "half_gap"):
                assert not og.eg.covers(
                    trial[key], profiles[f"uniform_{wrong}"]["bounds"][key]
                )
            if panel["kind"] == "native":
                a, b = panel["maximum_fraction"]
                assert a < 0.0185 and b < 0.0213
                assert np.ptp(trial["kappa"]) < 4.52e-6
                assert np.ptp(trial["half_gap"]) < 3.28e-6
