"""Check the unselected path predictions against independently timed pulses."""

import json

import numpy as np
from pytest import approx
from scipy.sparse import coo_matrix

from model.candidate_laws.reciprocal_seam.openwave.experiments.loop_caps import (
    histogram_check as hist,
)
from model.candidate_laws.reciprocal_seam.openwave.experiments.loop_caps import release


def test_final_flux_and_electric_sum():
    s = hist.Survey(4)
    c = s.full
    a, b, d = zip(*[(i, j, x) for j, f in enumerate(c.curl) for i, x in f.items()])
    C = coo_matrix((d, (a, b)), shape=(len(c.seams), c.faces)).tocsr()
    trails, setup, names, phases = hist.backgrounds(c, C, np.array(c.areas, float))
    data = json.loads((hist.HERE / "histogram.json").read_bytes())
    assert (
        trails == data["loops"]
        and list(setup["colours"]) == data["preparation"]["colours"]
    )
    assert setup["approaches"] == data["preparation"]["approaches"]
    for sgn in (1, -1):
        # The second route uses exact rational time histories and no
        # Laplacian inverse. Compare on all 7,680 edges.
        total = np.zeros(len(c.seams))
        for n, z in enumerate(release.series(s, {1: 1, 289: sgn}, through=12)):
            if n in (10, 12):
                assert np.max(abs(total - phases[:, names.index((n, sgn))])) < 1.0e-12
            total -= C @ np.array([z.get(j, 0.0) for j in range(c.faces)], float) / 3


def test_material_marginal():
    data = json.loads((hist.HERE / "histogram.json").read_bytes())
    forecast = json.loads((hist.HERE / "readings.json").read_bytes())
    for field in ("seed", "archive_sha256", "manifest_sha256"):
        assert data[field] == forecast[field]
    at = forecast["transfers"]["stations"]["9"]
    assert data["packet"] == at["packet"]
    fixed = at["inward_together_opposite_difference"]
    assert data["histories"] == 2292
    for trial in data["arms"]:
        i = int(trial["relative_sign"] < 0)
        for q, row in trial["readings"].items():
            bins = row["probabilities"]
            assert abs(sum(bins.values()) - 1) < 5.0e-10 and min(bins.values()) >= 0
            assert row["shift"] == approx(sum(row["arm_shifts"]) / 2, abs=1.0e-14)
            assert row["initial"] == approx(fixed[trial["steps"]][q][i], abs=1.0e-10)
            assert row["extrapolated"] == approx(row["initial"], abs=1.0e-11)
            if q == "0":
                assert abs(row["shift"]) < data["shift_truncation"]
            elif trial["steps"]:
                assert min(row["arm_shifts"]) < 0 < max(row["arm_shifts"])
    for contrast in data["contrast"]:
        n = contrast["steps"]
        for q, r in contrast["plus_minus"].items():
            assert r["initial"] == approx(fixed[n][q][2], abs=2.0e-10)
            if q == "0":
                assert all(value == 0 for value in r.values())
            else:
                assert (1 if n == 10 else -1) * r["shift"] > 2 * data[
                    "shift_truncation"
                ]
                assert r["initial"] == approx(r["inferred"], rel=0.00013)
                assert r["initial"] == approx(r["extrapolated"], abs=2.0e-12)
