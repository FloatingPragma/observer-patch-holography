"""Test a fixed vacuum rate and acoustic ruler for every flat dust fraction."""

import argparse
from functools import lru_cache
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import minimize_scalar
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from level202_bao import (BAO_FILES, C_KM_S, PLANCK_H0, RD, SOURCES, postdictions,
                          predicted_distance_ratios, read_bao)


def distance_bounds(z, names, matter, product):
    """Enclose each distance with lower and upper sums of a decreasing integrand."""
    bins = 4096
    grid = z[:, None] * np.linspace(0, 1, bins + 1)
    values = C_KM_S / product * np.sqrt((1 - matter) / (1 + matter * np.expm1(3 * np.log1p(grid))))
    radial = values[:, -1]
    transverse_bounds = (z * values[:, 1:].mean(axis=1), z * values[:, :-1].mean(axis=1))
    bounds = []
    for transverse in transverse_bounds:
        volume = np.cbrt(z * radial * transverse**2)
        bounds.append(np.select([names == "DH_over_rs", names == "DM_over_rs",
                                 names == "DV_over_rs"], [radial, transverse, volume], default=np.nan))
    # Round away from the interval, in units of distance/ruler. The largest
    # coordinate is below 100 and the sums use double precision.
    return bounds[0] - 1e-10, bounds[1] + 1e-10


def test_branch(z, names, observed, covariance, vacuum_rate, ruler):
    """Invert a Gaussian mean-vector ellipsoid, including its full covariance."""
    product = vacuum_rate * ruler
    whitener = solve_triangular(np.linalg.cholesky(covariance), np.eye(len(z)), lower=True)
    critical = float(chi2.ppf(0.95, len(z)))

    def residual_norm_squared(matter):
        h0_rd = product / np.sqrt(1 - matter)
        residual = observed - predicted_distance_ratios(z, names, matter, h0_rd)
        white = whitener @ residual
        return float(white @ white)

    fit = minimize_scalar(residual_norm_squared, bounds=(0, 1), method="bounded",
                          options={"xatol": 1e-12})
    if not fit.success:
        raise ArithmeticError("Could not find a candidate matter fraction")

    @lru_cache(maxsize=None)
    def bounds_at(matter):
        return distance_bounds(z, names, matter, product)

    def norm_bounds(lower, upper):
        # Every predicted distance decreases with matter at fixed H_Lambda*r_d.
        lo, hi = bounds_at(upper)[0], bounds_at(lower)[1]
        centre = whitener @ (observed - (lo + hi) / 2)
        radius = abs(whitener) @ ((hi - lo) / 2)
        near = np.maximum(0, abs(centre) - radius)
        far = abs(centre) + radius
        return float(near @ near), float(far @ far)

    witness = norm_bounds(fit.x, fit.x)
    if not witness[0] <= fit.fun <= witness[1]:
        raise ArithmeticError("Integrated fit disagrees with the monotone quadrature bounds")
    result = {"vacuum_rate_km_s_Mpc": vacuum_rate, "sound_ruler_Mpc": ruler,
              "best_fit_matter_fraction": fit.x, "best_fit_chi_squared": fit.fun,
              "chi_squared_at_fit_enclosure": witness, "ellipsoid_threshold": critical}
    if witness[1] < critical:
        return dict(result, intersects_95_percent_ellipsoid=True)

    pending = [(0., 1.)]
    excluded = []
    while pending:
        lower, upper = pending.pop()
        lower_chi, _ = norm_bounds(lower, upper)
        if lower_chi > critical:
            excluded.append((lower, upper, lower_chi))
            continue
        if upper - lower < 1e-10:
            raise ArithmeticError("Interval enclosure cannot decide this branch at this precision")
        middle = (lower + upper) / 2
        pending.extend([(lower, middle), (middle, upper)])
    if sum(hi - lo for lo, hi, _ in excluded) != 1:
        raise ArithmeticError("Exclusion certificate did not cover the full matter range")
    return dict(result, intersects_95_percent_ellipsoid=False,
                entire_domain_lower_chi_squared=min(bound for _, _, bound in excluded),
                dyadic_intervals_covering_unit_domain=len(excluded))


def run():
    z, names, original, replacement = read_bao()
    model = postdictions()
    oph = float(model["conditional_vacuum"]["H_Lambda_km_s_Mpc"])
    matter = float(model["conditional_dust_history"]["matter_fraction_at_a1"])
    planck = PLANCK_H0 * np.sqrt(1 - matter)
    result = {"input_sha256": BAO_FILES, "sources": SOURCES, "confidence_per_likelihood": 0.95,
              "number_of_distance_readings": len(z), "supplied_fiducial_ruler_Mpc": RD}
    for label, (data, covariance) in [("original_DR2", original), ("alternative_forest", replacement)]:
        result[label] = {name: test_branch(z, names, data, covariance, rate, RD)
                         for name, rate in [("Level_202", oph), ("Planck_vacuum_reference", planck)]}
    # Recovery of a known mean and exact H_Lambda*r_d degeneracy at all redshifts.
    planted = predicted_distance_ratios(z, names, 0.26, oph * RD / np.sqrt(1 - 0.26))
    control = test_branch(z, names, planted, original[1], oph / 2, RD * 2)
    if not control["intersects_95_percent_ellipsoid"] or abs(control["best_fit_matter_fraction"] - 0.26) > 1e-7:
        raise ArithmeticError("Planted matter or reciprocal rate/ruler rescaling failed")
    return dict(result, planted_matter_and_scale_control=control)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("runtime") / "fixed_vacuum_bao.json")
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2, allow_nan=False) + "\n")
