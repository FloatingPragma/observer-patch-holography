"""The same +Y launch and stop match across instruments at HY but not UT."""

import json
from math import log, sqrt

import numpy as np

from ..row_26 import ray_transport as ray
from . import visit_phase as phase


def test_matching_endpoints():
    a = json.loads(phase.OUT.read_text())
    b = json.loads(ray.OUTPUT.read_text())
    assert all(a[k] == b[k] for k in ("manifest", "extract", "homes"))
    assert b["arms"] == list(phase.BANKS) and b["ports"] == ["HY", "UT"]
    assert a["visit_and_HY_turns"][-1] == [b["stop"], 1] == [4, 1]
    assert b["axes"] == "XYZ" and b["launch"][2] == "+Y"
    assert b["outcomes"][:2] == ["+", "-"]
    assert b["seed"] != a["seed"]
    means = phase.signed(phase.counts(a)) / a["starts_per_question"]
    ray_error = sqrt(2 * log(2 * 16 / 1e-6) / b["trials"])
    # Keep just the +Y preparation in the angular experiment. Its independent
    # Z,Y means correspond to the raw and negated one-turn means on the pair.
    rates = phase.signed(np.array(b["counts"])[:, 2]) / b["trials"]
    actual = rates[:, :, [2, 1]]
    theory = phase.signed(ray.experiment()[3, :, 2])[:, :, [2, 1]]
    assert abs(actual - theory).max() < ray_error
    direct = means[:, [3, 1], -1, 1] * [1, -1]
    forecast = []
    for bank in means[:, [3, 1]]:
        pending = []
        for link in bank:
            # Only the three earlier calibration launches and current pre-reading.
            f = phase.decode(link[:3])[0]
            pending.append(link[0, 1] + f @ (link[-1, 0] - link[0, 0]))
        forecast.append(pending)
    forecast = np.array(forecast) * [1, -1]
    assert abs(actual[:, 0] - direct[:, 0]).max() < 0.000034
    assert abs(actual[:, 0] - forecast[:, 0]).max() < 0.000067
    assert phase.ERROR + ray_error < 0.000278
    assert abs(actual[:, 1] - direct[:, 1]).min() > 0.150
    assert abs(actual[:, 1] - forecast[:, 1]).min() > 0.150
    own = phase.signed(phase.laws())[:, [3, 1], 3, 1, 1] * [1, -1]
    np.testing.assert_allclose(own[:, 0], theory[:, 0], atol=2e-14, rtol=0)
    assert abs(own[:, 1] - theory[:, 1]).min() > 0.150
