import json

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_28.layer2_predictions.same_flight import sky_test as sky
from model.candidate_laws.reciprocal_seam.openwave.receipts import matches


def test_paired_widths_keep_targets_and_reference_offsets():
    with np.load(sky.DES_CACHE, allow_pickle=False) as data:
        a, b = [{key: data[f"{label}_{key}"] for key in ("cid", "z", "width", "error")}
                for label in sky.DES_INPUTS]
    original = sky.paired_widths(a, b)
    reordered = {key: value[::-1] for key, value in b.items()}
    assert sky.paired_widths(a, reordered) == original
    identical = sky.paired_widths(a, a)
    assert identical["paired_reference_contrast_shift"] == 0
    assert original["low_and_high_counts"] == [651, 814]
    assert 15.46 < original["absolute_shift_over_forecast_separation"] < 15.47
    with pytest.raises(ValueError, match="Redshift differs"):
        sky.paired_widths(a, {**b, "z": b["z"]+.001})
    assert matches(sky.OUT, sky.rounded_report())


def test_held_aging_density_matches_scalar_calibration_integral():
    from scipy.integrate import quad

    z, rate, errors = np.array([[r[k] for k in ("z", "rate", "sigma")]
                                for r in json.loads(sky.AGES.read_bytes())]).T
    near = z < .2
    for exponent in (0., sky.FIT_B, 1.):
        mean, covariance, result = sky.age_forecast(z, rate, errors, exponent)
        shape = (1+z)**(-exponent)
        gain, sd = result["nearby_gain"], result["gain_sd"]
        diagonal_normalizer = sum(np.log(2*np.pi*errors[~near]**2))

        def weighted_density(offset):
            residual = (rate[~near]-(gain+offset*sd)*shape[~near])/errors[~near]
            return np.exp(-.5*(residual@residual+diagonal_normalizer+offset**2))/np.sqrt(2*np.pi)

        probability, _ = quad(weighted_density, -12, 12, epsabs=1e-17)
        assert abs(-2*np.log(probability)-result["held_minus_twice_log_density"]) < 1e-8
        # Held observations do not calibrate the common gain or its uncertainty.
        changed = rate.copy()
        changed[~near] += 1
        other_mean, other_covariance, _ = sky.age_forecast(z, changed, errors, exponent)
        np.testing.assert_array_equal(other_mean, mean)
        np.testing.assert_array_equal(other_covariance, covariance)
    age = sky.aging(json.loads(sky.AGES.read_bytes()))
    assert .5 < age["equal_prior_success_ceiling_any_rule"] < .528
    assert sky.gaussian_kl(mean, covariance, mean, covariance) == pytest.approx(0, abs=1e-10)
