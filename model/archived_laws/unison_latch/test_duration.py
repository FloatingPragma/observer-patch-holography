"""Angular control and a conservative interval at a dyadic boundary."""

import json
from math import asin, pi, sqrt

import numpy as np
import pytest
from ..chime import ports
from . import acquire as A, clock, duration, forecast as F


def test_conditioned_duration():
    result = duration.report()
    saved = json.loads((A.HERE / "duration.json").read_bytes())
    for key in ("radius", "free_loss_bound", "straight_chord_bound", "schedule_upper"):
        assert result[key] == pytest.approx(saved[key], abs=1e-10)
    assert result["schedule_upper"] < 1 and result["max_depth"] == 13
    assert [t["misses"] for t in result["trials"]] == [0, 2, 2, 4]


def test_new_clock_banks():
    result = clock.score()
    saved = json.loads((A.HERE / "clock_read.json").read_bytes())
    assert result["receipt"] == saved["receipt"]
    assert result["brackets"] == saved["brackets"]
    assert result["hits"] == [[True] * 3, [False] * 3]
    frozen = json.loads((A.HERE / "clock_forecast.json").read_bytes())
    _, _, (info, t, _) = next(A.load("fit"))
    meter, entry, mesh = F.response(info, t)
    for idx, loss in enumerate([0, clock.LOSS]):
        pair = duration.pair(mesh, entry, meter["turn"], 1 - loss)
        # Direct partial trace in the arriving bases, independent of
        # the sine-law inversion.
        joint = pair[0] @ F.H @ pair[1].T / sqrt(2)
        for j, ray in enumerate(clock.rays()):
            assert np.linalg.norm(ray[:3]) == pytest.approx(1)
            p = np.linalg.norm(ray.conj() @ joint) ** 2
            assert p == pytest.approx(frozen["predictions"][idx][j], abs=1e-11)
            lo, hi = result["brackets"][j]
            if idx == 0:
                assert lo - 1e-9 <= p <= hi + 1e-9
            else:
                assert p > hi + 3e-4
    assert (
        result["brackets"][1][1] < result["brackets"][0][0] < result["brackets"][2][0]
    )
    w = ports.N[1, 0] ** 2
    width = 2**-clock.STEPS + 1e-9
    slack = 6 / pi * asin(2 * width / sqrt(w * (1 - w)))
    assert slack < 2.05e-6
    assert sqrt(2 * slack - slack**2) < 0.00203 < duration.EDGE
