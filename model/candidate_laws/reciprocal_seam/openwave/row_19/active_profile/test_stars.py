"""Archive-free controls for the planar sign and release comparisons."""

import json
from math import isclose, pi, sqrt

import numpy as np
from scipy.linalg import hadamard

from model.candidate_laws.reciprocal_seam.openwave.row_19.active_profile import (
    fixed_energy,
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


def test_signed_parity_and_price_matching():
    signs, _, _ = fixed_energy.contrasts(5)
    parity = signs[:, 1:].prod(axis=1)
    rows = json.loads((meter.HERE / "fixed-energy.json").read_text())["minimal"]
    costs = []
    for t in (-0.5, 0.5):
        weights = (1 + t * parity) / len(signs)
        costs.append(float(weights @ np.log(len(signs) * weights)))
        assert isclose(weights @ parity, t)
        # Direct marginal check over all three-sign books.
        for i in range(5):
            for j in range(i):
                for k in range(j):
                    encoded = ((signs[:, [i, j, k]] + 1) // 2) @ [1, 2, 4]
                    assert np.all(np.bincount(encoded, weights=weights) == 1 / 8)
    assert all(isclose(d, rows["relative_entropy_nats"]) for d in costs)
    price = rows["prices"]
    assert (
        price["min_single_copy"]
        < price["max_single_copy"]
        < price["equalized"]["initial_total"]
    )
    assert price["equalized"]["max_spread"] < 1e-9
    assert price["minimum_gap_ignoring_global_reversal"] > 0.004
    bins = rows["motion"]["inward"]["mean_by_radius"]
    for row in bins[1:3]:
        assert abs(row["baseline"]) < abs(row["parity_slope"]) / 2
    table = rows["parity_response"]
    response = np.array(table["inward_coefficients"])
    assert np.linalg.matrix_rank(response, tol=1e-8) == 4
    base = np.array([x["baseline"] for x in bins])
    estimate = base + table["joint_parities"] @ response
    assert np.max(abs(estimate - table["observed"])) < 1e-12
    assert rows["radial_test"]["cancellation_min_weight"] > 0
    survey = json.loads((meter.HERE / "fixed-energy.json").read_text())["larger"]
    control = survey["radial_test"]["optimized_directional_control"]
    assert 0 < control["min_r_delta_a"] < control["max_r_delta_a"] / 1e4
    assert survey["radial_test"]["worst_error_floor"] > 0.88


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
