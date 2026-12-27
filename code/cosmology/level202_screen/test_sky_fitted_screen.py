"""Check the stored receipt of sky_fitted_screen.py; with CAMB 1.6.6 recompute its backgrounds and the 202 fit."""

import json
from math import asinh, log, sqrt
from pathlib import Path
import sys

import numpy as np
import pytest
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "runtime" / "sky_fitted_screen.json"
SIZES = ("201", "202", "203")


@pytest.fixture(scope="module")
def receipt():
    return json.loads(RECEIPT.read_text())


def printed(value, text):
    """True when value rounds to the decimal string that the papers print."""
    decimals = len(text.split(".")[1]) if "." in text else 0
    return abs(value - float(text)) <= 0.5 * 10.0**-decimals


def check_fits(receipt, block, narrow201, scores, rates, shares, age):
    prior = receipt["inputs"]["distance_priors"]
    inverse = np.linalg.inv(prior["covariance"])
    radiation = receipt["supplied"]["omega_radiation_from_CAMB_closure"]
    levels = block["levels"]
    vacuum = {size: receipt["levels"][size]["omega_Lambda"] for size in SIZES}
    for size in SIZES:
        assert levels[size]["omega_Lambda"] == vacuum[size]
        for box in ("original_bounds", "wider_bounds"):
            fit = levels[size][box]
            residual = np.array(fit["readings"]) - prior["mean"]
            assert residual @ inverse @ residual == pytest.approx(fit["chi_squared"], rel=1e-9, abs=1e-12)
            assert fit["h"] ** 2 == pytest.approx(fit["omega_m"] + radiation + vacuum[size], rel=1e-13)
            assert fit["chi_squared"] == pytest.approx(min(s["chi_squared"] for s in fit["starts"]), rel=1e-12)
    wide = {size: levels[size]["wider_bounds"] for size in SIZES}
    assert all(fit["active_bounds"] == [0, 0] for fit in wide.values())
    assert max(s["chi_squared"] for s in wide["201"]["starts"]) - wide["201"]["chi_squared"] < 0.01
    assert levels["201"]["original_bounds"]["active_bounds"] == [-1, 1]
    assert printed(levels["201"]["original_bounds"]["chi_squared"], narrow201)
    for size, score, rate, share in zip(SIZES, scores, rates, shares, strict=True):
        assert printed(wide[size]["chi_squared"], score)
        assert printed(wide[size]["H0_km_s_Mpc"], rate)
        assert printed(100 * wide[size]["matter_share"], share)
    assert printed(wide["202"]["age_Gyr"], age)


def check_bands(block, scores, within_one, split):
    rows = [block["levels"][size]["planck_613_bands_at_frozen_fit"] for size in SIZES]
    rows.append(block["free_horizon_control"]["planck_613_bands_at_frozen_fit"])
    for row in rows:
        assert row["bands"] == 613
        assert sum(row["successive_contributions"].values()) == pytest.approx(row["chi_squared"], rel=1e-10)
    assert [row["within_one_marginal_sigma"] for row in rows] == within_one
    for row, text in zip(rows, scores, strict=True):
        assert printed(row["chi_squared"], text)
    parts = rows[1]["successive_contributions"]
    for key, text in zip(("TT", "TE_given_TT", "EE_given_TT_TE"), split, strict=True):
        assert printed(parts[key], text)


def check_ladder(block, residual, offset, chance):
    ladder = block["ladder"]
    low, high = ladder["one_error_interval_omega_Lambda"]
    assert low < ladder["omega_Lambda_rung_202"] < ladder["omega_Lambda_free_fit"] < high
    assert ladder["residual_at_202_in_combined_errors"] == pytest.approx(
        sqrt(block["levels"]["202"]["wider_bounds"]["chi_squared"]), rel=1e-12
    )
    assert ladder["chance_that_a_randomly_offset_ladder_has_a_rung_inside"] == pytest.approx(log(high / low) / log(4))
    # The one-error interval reaches about 3 percent of the vacuum term to either side of the free fit.
    assert all(abs(abs(end) - 0.03) < 0.001 for end in ladder["one_error_interval_relative_to_free_fit"])
    assert printed(ladder["residual_at_202_in_combined_errors"], residual)
    assert printed(ladder["rung_offset_in_linear_sigma"], offset)
    assert printed(ladder["chance_that_a_randomly_offset_ladder_has_a_rung_inside"], chance)


def check_galaxies(block, published):
    galaxies = block["galaxy_forecast_at_202_sky_fit"]
    for name, (point, predictive, tail, contrast, forecast, spread) in published.items():
        case = galaxies[name]
        assert printed(case["point_chi_squared"], point)
        assert printed(case["predictive_chi_squared"], predictive)
        assert printed(case["predictive_tail_13"], tail)
        assert case["predictive_tail_13"] == pytest.approx(chi2.sf(case["predictive_chi_squared"], 13), rel=1e-9)
        assert case["point_tail_13"] == pytest.approx(chi2.sf(case["point_chi_squared"], 13), rel=1e-9)
        assert case["ruler_free_tail_6"] == pytest.approx(chi2.sf(case["ruler_free_chi_squared"], 6), rel=1e-9)
        assert abs(case["predictive_chi_squared_with_half_steps"] - case["predictive_chi_squared"]) < 0.07
        assert printed(case["ruler_free_chi_squared"], contrast) and case["ruler_free_contrasts"] == 6
        point_at = case["transverse_at_z_0_934"]
        assert printed(point_at["forecast"], forecast) and printed(point_at["forecast_spread"], spread)
        assert printed(point_at["DESI"], "21.576") and printed(point_at["DESI_sigma"], "0.162")
        assert np.sqrt(np.diag(case["propagated_forecast_covariance"])) == pytest.approx(case["forecast_spread"])


def check_against_earth(receipt, block, published):
    fit = block["levels"]["202"]["wider_bounds"]
    earth = block["against_earth_at_202"]
    planck, ladder = receipt["inputs"]["planck_2018_comparison"], receipt["inputs"]["distance_ladder"]
    for key, text in published.items():
        row = earth[key]
        centre, sigma = ladder["H0_km_s_Mpc"] if key == "H0_against_distance_ladder" else planck[key]
        value = fit["H0_km_s_Mpc"] if key == "H0_against_distance_ladder" else fit[key]
        assert row["fit"] == value
        assert row["standard_errors"] == pytest.approx((value - centre) / sigma, rel=1e-12)
        assert printed(row["standard_errors"], text)


def check_background(receipt, rows, share):
    vacuum = receipt["levels"]["202"]["omega_Lambda"]
    gyr = 365.25 * 86400e9
    ratio = share / (1 - share)
    dust = rows["dust_and_vacuum"]
    hubble_time = 3.0856775814913673e19 / (100 * sqrt(vacuum)) / gyr
    assert dust["H0_km_s_Mpc"] == pytest.approx(100 * sqrt(vacuum / (1 - share)), rel=1e-12)
    assert dust["age_Gyr"] == pytest.approx(2 / 3 * asinh(1 / sqrt(ratio)) * hubble_time, rel=1e-12)
    assert dust["acceleration_onset_redshift"] == pytest.approx((2 / ratio) ** (1 / 3) - 1, rel=1e-12)
    camb = rows["camb"]
    assert camb["matter_share"] == pytest.approx(share, rel=1e-9)
    assert camb["age_Gyr_converged_integral_of_CAMB_H"] / camb["age_Gyr"] - 1 == pytest.approx(2e-5, abs=1e-5)
    assert camb["acceleration_onset_redshift"] == pytest.approx(camb["acceleration_onset_redshift_three_terms"], abs=1e-5)


def test_distance_priors_are_table_one_of_chen_huang_wang(receipt):
    prior = receipt["inputs"]["distance_priors"]
    sigma = np.array([0.0046, 0.090, 0.00015])
    rho = np.array([[1, 0.46, -0.66], [0.46, 1, -0.33], [-0.66, -0.33, 1]])
    assert prior["mean"] == [1.7502, 301.471, 0.02236]
    np.testing.assert_allclose(prior["covariance"], rho * np.outer(sigma, sigma), rtol=1e-12, atol=0)


def test_readout_returns_the_priors_at_planck_means(receipt):
    check = receipt["readout"]["check_at_planck_means"]
    # The readout of the papers returns the published R and l_A within a third of their errors at Planck's
    # means; CAMB's own distance and sound horizon put l_A 3.3 errors higher.
    assert abs(check["prior_readout"]["R_pull"]) < 0.1 and abs(check["prior_readout"]["l_A_pull"]) < 0.3
    assert printed(check["camb_readout"]["l_A"] - check["prior_readout"]["l_A"], "0.32")
    assert printed(check["camb_readout"]["l_A_pull"], "3.3")


def test_vacuum_terms_of_the_three_sizes(receipt):
    vacuum = {size: receipt["levels"][size]["omega_Lambda"] for size in SIZES}
    assert vacuum["201"] / vacuum["202"] == pytest.approx(4, rel=1e-12)
    assert vacuum["203"] / vacuum["202"] == pytest.approx(0.25, rel=1e-12)
    assert 100 * sqrt(vacuum["202"]) == pytest.approx(55.26745, abs=5e-6)


def test_compressed_sky_at_three_sizes(receipt):
    check_fits(receipt, receipt, narrow201="5892.78", scores=("4064.76", "0.16790474", "818.07"),
               rates=("114.23", "67.02", "51.05"), shares=("6.37", "31.98", "70.69"), age="13.810")
    free = receipt["free_horizon_control"]
    assert free["chi_squared"] < 1e-12
    assert printed(free["H0_km_s_Mpc"], "67.27") and printed(free["omega_Lambda"], "0.3093")


def test_frozen_fits_on_the_planck_bands(receipt):
    test = receipt["inputs"]["planck_plik_lite"]["official_self_test"]
    assert test["replayed_log_likelihood"] == pytest.approx(test["release_log_likelihood"], abs=1e-5)
    check_bands(receipt, scores=("26745.2", "585.30", "4296.59", "584.73"), within_one=[162, 425, 199, 425],
                split=("207.18", "182.19", "195.93"))


def test_ladder_of_sizes(receipt):
    check_ladder(receipt, residual="0.41", offset="-0.41", chance="0.044")


def test_frozen_galaxy_forecast(receipt):
    galaxies = receipt["galaxy_distances"]
    assert len(galaxies["redshifts"]) == len(galaxies["quantities"]) == 13
    check_galaxies(receipt, {
        "fixed_screen": ("40.41", "39.46", "0.00017", "7.29", "22.070", "0.013"),
        "free_horizon": ("32.69", "15.44", "0.281", "6.92", "22.016", "0.132"),
    })


def test_conclusions_against_planck_and_the_ladder(receipt):
    check_against_earth(receipt, receipt, {
        "H0_km_s_Mpc": "-0.63", "matter_share": "0.62", "age_Gyr": "0.58", "thetastar_100": "-0.54",
        "H0_against_distance_ladder": "-5.8",
    })


def test_background_of_the_fit_and_of_the_copied_share(receipt):
    fitted = receipt["background_of_202_fit"]
    check_background(receipt, fitted, receipt["levels"]["202"]["wider_bounds"]["matter_share"])
    assert fitted["camb"]["age_Gyr"] == receipt["levels"]["202"]["wider_bounds"]["age_Gyr"]
    assert printed(fitted["camb"]["age_Gyr"], "13.810")
    assert printed(fitted["camb"]["age_Gyr_converged_integral_of_CAMB_H"], "13.811")
    assert printed(fitted["camb"]["acceleration_onset_redshift"], "0.620")
    assert printed(fitted["camb"]["event_horizon_Gly"], "16.82")
    copied = receipt["copied_share"]
    assert copied["matter_share"] == receipt["inputs"]["planck_2018_comparison"]["matter_share"][0]
    check_background(receipt, copied, copied["matter_share"])
    assert printed(copied["dust_and_vacuum"]["age_Gyr"], "13.92")
    assert printed(copied["dust_and_vacuum"]["H0_km_s_Mpc"], "66.79")
    assert printed(copied["photons_and_massless_neutrinos"]["age_Gyr"], "13.9116")
    for variant in ("camb", "photons_and_massless_neutrinos", "dust_and_vacuum"):
        assert printed(copied[variant]["acceleration_onset_redshift"], "0.63")
        assert printed(copied[variant]["event_horizon_Gly"], "16.8")
    angle = copied["acoustic_readings"]
    assert printed(angle["prior_readout"]["l_A_pull"], "13.0") and printed(angle["camb_readout"]["l_A_pull"], "16.5")
    assert printed(angle["thetastar_pull_against_planck"], "-13.3")


def test_camb_readout_check(receipt):
    block = receipt["camb_readout_check"]
    check_fits(receipt, block, narrow201="5479.70", scores=("4014.25", "0.41163828", "825.15"),
               rates=("114.26", "67.07", "51.14"), shares=("6.41", "32.10", "70.79"), age="13.784")
    check_bands(block, scores=("26155.27", "601.97", "4445.16", "598.24"), within_one=[155, 423, 199, 425],
                split=("216.58", "183.16", "202.23"))
    check_ladder(block, residual="0.64", offset="-0.64", chance="0.044")
    check_galaxies(block, {
        "fixed_screen": ("39.39", "38.47", "0.00024", "7.43", "22.064", "0.013"),
        "free_horizon": ("28.02", "14.32", "0.352", "6.84", "21.980", "0.132"),
    })
    check_against_earth(receipt, block, {
        "H0_km_s_Mpc": "-0.53", "matter_share": "0.78", "age_Gyr": "-0.55", "thetastar_100": "2.9",
        "H0_against_distance_ladder": "-5.7",
    })
    check_background(receipt, block["background_of_202_fit"], block["levels"]["202"]["wider_bounds"]["matter_share"])
    assert printed(block["background_of_202_fit"]["camb"]["acceleration_onset_redshift"], "0.617")
    assert printed(block["background_of_202_fit"]["camb"]["event_horizon_Gly"], "16.81")


def test_camb_recomputes_the_stored_backgrounds(receipt):
    camb = pytest.importorskip("camb")
    if camb.__version__ != receipt["software"]["camb"]:
        pytest.skip(f"the receipt was computed with CAMB {receipt['software']['camb']}")
    sys.path.insert(0, str(HERE))
    import sky_fitted_screen as sky

    # A CAMB spectrum computed earlier in the same process moves later recombination readings by about 1e-7,
    # so the tolerances sit above that shift.
    radiation = sky.radiation_term()
    assert radiation == pytest.approx(receipt["supplied"]["omega_radiation_from_CAMB_closure"], rel=1e-9)
    vacuum = receipt["levels"]["202"]["omega_Lambda"]
    galaxies = receipt["galaxy_distances"]
    z, kinds = np.array(galaxies["redshifts"]), np.array(galaxies["quantities"])
    for block, readout in ((receipt, sky.prior_readings), (receipt["camb_readout_check"], sky.camb_readings)):
        fit = block["levels"]["202"]["wider_bounds"]
        _, bg = sky.flat_model(vacuum, fit["omega_m"], fit["omega_b"], radiation)
        readings, derived = readout(bg, fit["omega_m"], fit["omega_b"])
        np.testing.assert_allclose(readings, fit["readings"], rtol=1e-6)
        assert derived["age"] == pytest.approx(fit["age_Gyr"], rel=1e-6)
        forecast = sky.drag_distances(bg, z, kinds, derived["rdrag"])
        np.testing.assert_allclose(forecast, block["galaxy_forecast_at_202_sky_fit"]["fixed_screen"]["forecast"],
                                   rtol=1e-6)
    at_means = sky.readout_check()
    stored = receipt["readout"]["check_at_planck_means"]
    for name in ("prior_readout", "camb_readout"):
        for key in ("R", "l_A"):
            assert at_means[name][key] == pytest.approx(stored[name][key], rel=1e-6)
    refit = sky.fixed_screen_fit(vacuum, radiation, sky.WIDER_BOUNDS, starts=(sky.STARTS[0],))
    assert refit["chi_squared"] == pytest.approx(receipt["levels"]["202"]["wider_bounds"]["chi_squared"], abs=1e-3)
