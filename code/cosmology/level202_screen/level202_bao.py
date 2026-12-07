"""Compare a fixed OPH horizon branch with DESI distance and structure-growth readings."""

import argparse
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import solve_triangular
from scipy.optimize import minimize_scalar

from model.cosmology import C, postdictions

HERE = Path(__file__).resolve().parent
BAO_DIRECTORY = HERE.parent / "paid_trail_bao"
C_KM_S = float(C) / 1000
RD = 147.05
PLANCK_H0 = 67.4
PLANCK_SIGMA8 = 0.811
BASE = "desi_gaussian_bao_ALL_GCcomb"
BAO_FILES = {
    f"{BASE}_mean.txt": "9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585",
    f"{BASE}_cov.txt": "252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509",
}
SOURCES = {
    "DR2_distance_release": "https://arxiv.org/html/2503.14738v3",
    "DR2_likelihood_files": "https://github.com/CobayaSampler/bao_data/tree/b7b8a36e9bccb063081f811f323cada21ab5fbdd/desi_bao_dr2",
    "DR2_full_shape_Lyman_alpha": "https://arxiv.org/html/2607.27410#S5.SS3",
    "Planck_flat_LCDM": "https://arxiv.org/abs/1807.06209",
    "DESI_nearby_velocity_and_density_growth": "https://arxiv.org/abs/2512.03230",
}


def expansion(z, matter):
    return np.sqrt(1.0 + matter * (np.power(1.0 + z, 3) - 1.0))


def predicted_distance_ratios(z, names, matter, h0_times_rd):
    values = []
    for redshift, name in zip(z, names, strict=True):
        radial = C_KM_S / (h0_times_rd * expansion(redshift, matter))
        transverse = C_KM_S / h0_times_rd * quad(lambda u: 1.0 / expansion(u, matter), 0, redshift)[0]
        observables = {"DH_over_rs": radial, "DM_over_rs": transverse,
                       "DV_over_rs": np.cbrt(redshift * radial * transverse**2)}
        values.append(observables[name])
    return np.array(values)


def angular_radial_shape(z, names, observed, covariance, matter):
    """Test DM/DH at each paired redshift without estimating a distance scale."""
    pairs = []
    contrasts = []
    for redshift in np.unique(z):
        positions = {name: i for i, name in enumerate(names) if z[i] == redshift}
        if not {"DM_over_rs", "DH_over_rs"} <= positions.keys():
            continue
        i, j = positions["DM_over_rs"], positions["DH_over_rs"]
        # F_AP = E(z) integral_0^z du/E(u) for a flat background.
        shape = expansion(redshift, matter) * quad(lambda u: 1 / expansion(u, matter), 0, redshift)[0]
        contrast = np.zeros(len(z))
        contrast[i], contrast[j] = 1, -shape
        pairs.append({"z": float(redshift), "measured_DM_over_DH": float(observed[i] / observed[j]),
                      "predicted_DM_over_DH": float(shape)})
        contrasts.append(contrast)
    matrix = np.array(contrasts)
    residual = matrix @ observed
    projected = matrix @ covariance @ matrix.T
    whitened = solve_triangular(np.linalg.cholesky(projected), residual, lower=True)
    for scale in (60.0 * RD, 75.0 * RD):
        prediction = predicted_distance_ratios(z, names, matter, scale)
        if not np.allclose(matrix @ prediction, 0, rtol=0, atol=4e-14):
            raise ValueError("The radial/angular comparison retained a common distance scale")
    return {"pairs": pairs, "linear_residuals": residual.tolist(), "covariance": projected.tolist(),
            "chi_squared": float(whitened @ whitened), "contrasts": len(pairs)}


def read_bao():
    for filename, expected in BAO_FILES.items():
        if sha256((BAO_DIRECTORY / filename).read_bytes()).hexdigest() != expected:
            raise ValueError(f"DESI input digest differs for {filename}")
    raw = np.loadtxt(BAO_DIRECTORY / f"{BASE}_mean.txt", dtype=str, skiprows=1)
    z, observed, names = raw[:, 0].astype(float), raw[:, 1].astype(float), raw[:, 2]
    covariance = np.loadtxt(BAO_DIRECTORY / f"{BASE}_cov.txt")
    if len(z) != 13 or covariance.shape != (13, 13) or not np.array_equal(covariance, covariance.T):
        raise ValueError("Unexpected DR2 likelihood layout")
    # Eq. (26) of DR2 IV replaces the old z=2.33 Ly-alpha pair from the same survey.
    mask = z == 2.33
    if names[mask].tolist() != ["DH_over_rs", "DM_over_rs"] or np.any(covariance[np.ix_(mask, ~mask)] != 0):
        raise ValueError("Expected a separate DH, DM block at z=2.33")
    updated = observed.copy()
    updated[mask] = [8.600, 39.32]
    updated_cov = covariance.copy()
    cross = 0.225 * 0.066 * 0.33
    updated_cov[np.ix_(mask, mask)] = [[0.066**2, cross], [cross, 0.33**2]]
    return z, names, (observed, covariance), (updated, updated_cov)


def likelihood(z, names, observed, covariance, models):
    chol = np.linalg.cholesky(covariance)
    to_white = lambda values: solve_triangular(chol, values, lower=True)
    data = to_white(observed)

    def profile_ruler(matter):
        # At fixed matter fraction every predicted ratio scales as 1 / (H0 rd).
        unit = predicted_distance_ratios(z, names, matter, C_KM_S)
        whitened = to_white(unit)
        scale = (whitened @ data) / (whitened @ whitened)
        predicted = scale * unit
        residual = to_white(observed - predicted)
        return {"matter_fraction": float(matter), "H0_times_rd_km_s": float(C_KM_S / scale),
                "chi_squared": float(residual @ residual), "predicted_ratios": predicted.tolist()}

    fits = {}
    for label, (h0, matter) in models.items():
        predicted = predicted_distance_ratios(z, names, matter, h0 * RD)
        residual = to_white(observed - predicted)
        fits[label] = {
            "fixed_ruler_chi_squared": float(residual @ residual), "predicted_ratios": predicted.tolist(),
            "with_free_H0_times_rd": profile_ruler(matter),
        }
    fit = minimize_scalar(lambda m: profile_ruler(m)["chi_squared"], bounds=(0.01, 0.99), method="bounded",
                          options={"xatol": 1e-12})
    if not fit.success:
        raise ValueError("The free flat benchmark could not be minimized")
    return {"measured_ratios": observed.tolist(), "covariance": covariance.tolist(),
            "fixed_cases": fits, "DESI_only_fit_both_parameters": profile_ruler(fit.x)}


def linear_growth(matter, z):
    """Growing density mode if the late-time branch also obeys the GR dust perturbation equation."""
    a = 1 / (1 + z)

    def hubble(x):
        return sqrt(matter / x**3 + 1 - matter)

    def integral(x):
        return quad(lambda s: 1 / (s * hubble(s))**3, 0, x, epsabs=1e-13)[0]

    e = hubble(a)
    area = integral(a)
    growth = e * area / integral(1)
    rate = -1.5 * (matter / (a**3 * e**2)) + 1 / (a * a * e**3 * area)
    return growth, rate


def check_growth(matter, z):
    def derivatives(log_a, values):
        e = np.exp(log_a)
        instantaneous_matter = matter / (matter + (1 - matter) * e**3)
        amplitude, speed = values
        return speed, 1.5 * instantaneous_matter * amplitude - (2 - 1.5 * instantaneous_matter) * speed

    initial = 1e-4
    solver = solve_ivp(derivatives, (np.log(initial), 0), [initial, initial], dense_output=True,
                       rtol=1e-10, atol=1e-12)
    if not solver.success:
        raise ValueError("Independent growth-equation integration failed")
    amplitude, speed = solver.sol(-np.log1p(z))
    normalized = amplitude / solver.y[0, -1]
    growth, rate = linear_growth(matter, z)
    if max(abs(growth - normalized), abs(rate - speed / amplitude)) > 2e-8:
        raise ValueError("Integral and differential density growth differ")


def compare():
    z, names, baoonly, fullshape = read_bao()
    model = postdictions()
    matter = float(model["conditional_dust_history"]["matter_fraction_at_a1"])
    h0 = float(model["conditional_dust_history"]["H0_km_s_Mpc"])
    vacuum_h = float(model["conditional_vacuum"]["H_Lambda_km_s_Mpc"])
    cases = {"OPH_conditional": (h0, matter), "Planck_flat_LCDM": (PLANCK_H0, matter),
             "matter_only_flat": (PLANCK_H0, 1.0)}
    # Check the analytic Einstein–de Sitter distances against the numerical quadrature.
    analytic = 2 * C_KM_S / (PLANCK_H0 * RD) * (1 - 1 / sqrt(1 + 2.33))
    numerical, = predicted_distance_ratios([2.33], ["DM_over_rs"], 1.0, PLANCK_H0 * RD)
    if not np.isclose(analytic, numerical, rtol=1e-12):
        raise ValueError("Matter-only control failed")
    rates = []
    for epoch in (0.0, 0.07, 0.3, 0.5, 0.7, 1.0, 1.5, 2.33):
        check_growth(matter, epoch)
        d, f = linear_growth(matter, epoch)
        a_matter = matter * (1 + epoch)**3
        acceleration = 1 - 1.5 * a_matter / (a_matter + 1 - matter)
        rates.append({"redshift": epoch, "OPH_H": h0 * expansion(epoch, matter),
                      "Planck_H": PLANCK_H0 * expansion(epoch, matter),
                      "OPH_and_Planck_acceleration_over_H_squared": acceleration,
                      "D_normalized_today": d, "f_sigma8_with_supplied_Planck_normalization": f * d * PLANCK_SIGMA8})
    return {
        "sources": SOURCES, "BAO_file_sha256": BAO_FILES,
        "distance_assumptions": "Spatially flat dust and vacuum, neglecting radiation on this low-redshift interval. "
                                "Hold the DESI fiducial sound horizon at 147.05 Mpc for both fixed benchmarks. "
                                "The Level 202 selection and the matter fraction have astronomical calibration ancestry.",
        "full_shape_covariance_assumptions": "Replace the old pair using the Lyman-alpha full-shape marginal errors "
                                            "and correlation 0.225. Keep zero cross-covariance with galaxy BAO. "
                                            "Do not combine the two fits as independent evidence.",
        "fiducial_rd_Mpc": RD, "fixed_cases_H0_and_matter": cases, "OPH_vacuum_H": vacuum_h,
        "redshift_of_OPH_transition": float(model["conditional_dust_history"]["acceleration_transition_redshift"]),
        "redshifts": z.tolist(), "quantity": names.tolist(),
        "DESI_DR2_BAO": likelihood(z, names, *baoonly, cases),
        "DESI_DR2_angular_radial_shape": {
            "shared_OPH_and_Planck_matter_fraction": angular_radial_shape(z, names, *baoonly, matter),
            "flat_matter_only_control": angular_radial_shape(z, names, *baoonly, 1.0),
        },
        "DESI_DR2_galaxies_plus_Lyman_alpha_full_shape": likelihood(z, names, *fullshape, cases),
        "structure_assumptions": "GR linear growing mode for pressureless matter, normalized with Planck sigma8. "
                                 "With the same matter fraction the normalized OPH and Planck curves coincide. "
                                 "No independent source amplitude or galaxy response is supplied by the archived seam journals.",
        "Planck_sigma8_input": PLANCK_SIGMA8, "DESI_consensus_at_z_0p07": [0.4497, 0.0548],
        "background_and_growth_predictions": rates,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE / "runtime" / "level202_bao.json")
    args = parser.parse_args()
    args.output.write_text(json.dumps(compare(), indent=2, allow_nan=False) + "\n")
