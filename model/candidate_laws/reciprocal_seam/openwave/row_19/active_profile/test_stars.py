"""Archive-free controls for the planar sign and release comparisons."""

import json
from math import isclose, pi, sqrt

import numpy as np
from scipy.linalg import hadamard

from model.candidate_laws.reciprocal_seam.openwave.row_19.active_profile import (
    sign_density,
    star_response as meter,
)


def test_independent_signed_launches_decouple():
    # Eight balanced stars with two independent choices of sign record.
    rng = np.random.default_rng(23)
    arms = rng.normal(size=(10, 3, 8))
    arms -= arms.mean(axis=1, keepdims=True)
    words = hadamard(8)[1:]
    fields = arms @ np.vstack([words, -words]).T
    home = fields[0].T
    remote = fields[1].T
    unit = home / np.linalg.norm(home, axis=1)[:, None]
    response = meter.locked(fields)
    shared = meter.T / sqrt(6) * np.sum(unit * remote) / len(unit)
    assert isclose(response["home_angular"][0, 1], shared)
    assert abs(shared) > 1e-5
    assert abs((unit @ remote.T).mean()) < 1e-12
    assert isclose(response["weak_ground"][0, 1], response["weak_ground"][1, 0])
    assert not isclose(response["home_angular"][0, 1], response["home_angular"][1, 0])


def test_fixed_hole_removes_contact():
    trial = meter.hole_test(2, 0.25, order=90)
    assert isclose(trial["trace_free_gradient"], -pi / 2)
    assert isclose(trial["fixed_hole_work_difference"], -pi / 2)
    assert isclose(trial["full_work_difference"], -pi)


def test_common_covariance_and_active_load():
    bank = sign_density.labels()
    assert bank.shape == (255, 256)
    words = hadamard(256)[1:]
    assert np.array_equal(words.T @ words, 256 * np.eye(256) - 1)
    data = json.loads((meter.HERE / "sign-density.json").read_text())
    assert data["fixed_single_stock_load"] == 5120
    for panel in data["panels"].values():
        for line in panel:
            assert isclose(
                line["field_energy"] / line["active"],
                panel[0]["field_energy_per_active"],
            )
            assert isclose(
                line["weak_ground_mean"] / line["active"],
                panel[0]["weak_ground_mean"] / 2,
            )
        assert (
            panel[0]["angular_mean_div_sqrt_k"]
            < 0.7 * panel[-1]["angular_mean_div_sqrt_k"]
        )
        assert isclose(
            panel[-1]["angular_mean_div_sqrt_k"],
            panel[-2]["angular_mean_div_sqrt_k"],
            rel_tol=0.01,
        )


def test_matched_motion_differs_from_work():
    work = json.loads((meter.HERE / "star-response.json").read_text())
    motion = json.loads((meter.HERE / "release-response.json").read_text())
    assert work["meta"] == motion["manifest"]
    assert motion["registered"]["homes"] == motion["full_matched"]["homes"]
    assert sum(x["home_inward"] for x in motion["registered"]["summary"]) == 123
    assert sum(x["home_inward"] for x in motion["full_matched"]["summary"]) == 177
    for row in motion["registered"]["summary"]:
        assert row["rms_r_times_transverse"] > abs(row["mean_r_times_home"])
    assert all(
        row["mean"] > 0 for row in work["charts"]["registered"]["dense"]["home_angular"]
    )
    assert motion["registered"]["summary"][0]["mean_r_times_home"] < 0
