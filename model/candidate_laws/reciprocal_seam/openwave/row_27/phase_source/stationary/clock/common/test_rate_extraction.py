"""Check the projection with the opposite incidence orientation and the raw clock control."""

import json
import math
from pathlib import Path

import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.clock.common.compare import (
    Survey,
    shell,
    experiment,
    compare_windows,
)

HERE = Path(__file__).resolve().parent


def test_seams_and_free_update():
    s = Survey(4)
    modes = shell(s)
    # Independently accumulate from faces instead of looking up seam sides.
    n = len(s.full.seams)
    C = np.zeros((n, 2), dtype=int)
    corners = set()
    for f, column in enumerate(modes):
        for edge, sign in s.full.curl[f].items():
            C[edge] += sign * column
            if len(s.full.curl[f]) == 5:
                corners.update(s.full.seams[edge])
    for f, column in enumerate(modes):
        gradient = sum(sign * C[e] for e, sign in s.full.curl[f].items())
        np.testing.assert_array_equal(gradient, len(s.full.curl[f]) * column)
    np.testing.assert_array_equal(C.T @ C, np.diag([11520, 5760]))
    touched = [i for i, e in enumerate(s.full.seams) if corners.intersection(e)]
    assert len(touched) == 120 and not C[touched, 1].any()
    assert C[s.full.index[4, 48], 1] == 1
    assert np.count_nonzero(C[:, 1]) == 4320


def test_common_control():
    data = json.loads((HERE.parent / "readings.json").read_text())
    pairs = compare_windows(data)
    for j, face in enumerate(("430", "434")):
        b, d = np.array(data["bright_dark_normal"])[:, j]
        r = pairs[face]
        denom = data["links"] * math.acos(2 / 3)
        assert abs(r["selective"] * denom - (b - d)) < 5e-10
        assert abs(r["common"]) < 1e-20
        assert abs(r["control_common"] + 2**-32) < 4e-17
        assert abs(r["control_selective"] - r["selective"]) < 1e-16
        assert abs(r["mean"]) > 1.69e-10


def test_predictions():
    output = experiment()
    record = json.loads((HERE / "contrasts.json").read_text())
    for name in ("geometry", "run", "weak_rate_derivatives"):
        assert output[name] == record[name]
    for key, row in output["receivers"].items():
        for name, value in row.items():
            assert abs(value - record["receivers"][key][name]) < 1e-20
    rim = HERE.parents[4] / "row_26/vacuum_release/resonant/modular"
    values = json.loads((rim / "readings.json").read_text())["rows"]
    for name, forecast in output["weak_rate_derivatives"].items():
        # Unit-normalized electric modes on a rim contact. One extra
        # charge third gives projection magnitude 3/sqrt(11520).
        v = values[name]
        assert abs(forecast["work"] - (v["energy"] - 52)) < 1e-8
        direct = v["weak"] * (3**2 / 11520) / (2 * 36 * math.sqrt(5))
        assert abs(forecast["bright"] - direct) < 1e-13
    trials = output["weak_rate_derivatives"]
    assert trials["same_work"]["work"] == 0 and trials["same_work"]["bright"] > 6e-7
    assert (
        trials["same_weak_light"]["work"] > 0.008
        and trials["same_weak_light"]["bright"] == 0
    )
