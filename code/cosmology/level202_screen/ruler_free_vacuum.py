"""Test the sign and dimensional scale of acceleration with published BAO and galaxy clocks."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import norm

# The existing DESI loader uses the OPH model package from the checkout root.
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from level202_bao import BAO_FILES, read_bao
from level202_chronometer_windows import PDF_SHA, SUB_Z, reported_rates, slopes
from level202_chronometers import CORR, H, MPC_KM, STAT, SYST, Z, screen_report

OUTPUT = Path(__file__).resolve().parent / "runtime" / "ruler_free_vacuum.json"


def acceleration_checks(z, kinds, observed, covariance):
    """A flat, nonaccelerating expansion requires F_AP >= (1+z) log(1+z)."""
    checks = []
    for j in np.flatnonzero(kinds == "DH_over_rs"):
        (i,) = np.flatnonzero((z == z[j]) & (kinds == "DM_over_rs"))
        floor = (1 + z[j]) * np.log1p(z[j])
        contrast = np.zeros(len(z))
        contrast[i], contrast[j] = -1, floor
        error = np.sqrt(contrast @ covariance @ contrast)
        delta = contrast @ observed
        checks.append(
            dict(
                z=z[j],
                coasting_ratio=floor,
                measured_ratio=observed[i] / observed[j],
                linear_contrast=delta,
                standard_error=error,
                z_score=delta / error,
            )
        )
    strongest = max(checks, key=lambda row: row["z_score"])
    return dict(
        pairs=checks,
        largest_at_z=strongest["z"],
        six_bin_one_sided_p_upper=min(1.0, len(checks) * norm.sf(strongest["z_score"])),
    )


def ratio_shape(z, kinds, values, covariance, critical):
    """Invert one Gaussian contrast; ratios of noisy measurements need not be Gaussian."""
    radial = np.flatnonzero(kinds == "DH_over_rs")
    i, j = radial[np.argmin(z[radial])], radial[np.argmax(z[radial])]
    a, b = values[i], values[j]
    coefficients = [
        b * b - critical**2 * covariance[j, j],
        -2 * (a * b - critical**2 * covariance[i, j]),
        a * a - critical**2 * covariance[i, i],
    ]
    if (
        coefficients[0] <= 0
        or np.polynomial.polynomial.polyval(a / b, coefficients[::-1]) > 0
    ):
        raise ValueError("Unbounded Fieller interval for these published inputs")
    klo, khi = np.sort(np.roots(coefficients))
    x, y = (1 + z[[i, j]]) ** 3
    if not (1 < klo <= a / b <= khi < np.sqrt(y / x)):
        raise ValueError("Shape interval crosses a branch boundary")

    def mu(k):
        return (k * k - 1) / (y - k * k * x)

    return dict(
        radial_z=z[[i, j]].tolist(),
        ratio=a / b,
        ratio_interval=[klo, khi],
        mu=mu(a / b),
        mu_interval=[mu(klo), mu(khi)],
    )


def window_enclosure(lo, hi):
    # Reported rates are reciprocals of slopes of age versus redshift. The
    # size of each positive consecutive age drop decreases with mu since its
    # integrand is 1 / [(1+z) sqrt(1+mu*(1+z)^3)]. Window coefficients may
    # have either sign, so endpoint evaluation of a fitted slope is insufficient.
    steps = np.arange(1, len(SUB_Z))
    weights = np.array(
        [slopes((np.arange(len(SUB_Z)) >= j).astype(float)) for j in steps]
    ).T

    def drops(m):
        u = 1 + SUB_Z
        age = 2 * np.log1p(np.sqrt(1 + m * u**3)) / 3 - np.log(u)
        return -np.diff(age)

    grid = np.linspace(lo, hi, 129)
    all_drops = np.array([drops(m) for m in grid])
    if not np.all(np.diff(all_drops, axis=0) < 0):
        raise ValueError("Age-drop monotonicity failed")
    positive, negative = np.maximum(weights, 0), np.minimum(weights, 0)
    lower_slope = all_drops[1:] @ positive.T + all_drops[:-1] @ negative.T
    upper_slope = all_drops[:-1] @ positive.T + all_drops[1:] @ negative.T
    # Pad outward well above float roundoff for the 53 retained bins.
    lower_slope -= 1e-10
    upper_slope += 1e-10
    if np.min(lower_slope) <= 0:
        raise ValueError("A fitted clock slope crosses zero")
    lower_rate = 1 / ((1 + Z) * upper_slope)
    upper_rate = 1 / ((1 + Z) * lower_slope)
    return np.min(np.mean(lower_rate, axis=1)), np.max(np.mean(upper_rate, axis=1))


def comparison(z, kinds, data, screen):
    observed, cov = data
    critical = norm.isf(0.025 / 2)
    shape = ratio_shape(z, kinds, observed, cov, critical)
    scale = reported_rates(1.0, shape["mu"])
    qlo, qhi = window_enclosure(*shape["mu_interval"])
    if not qlo < scale.mean() < qhi:
        raise ValueError(
            "The spectral-window reconstruction disagrees with its enclosure"
        )
    errors = np.hypot(STAT, SYST)
    clock_sigma = np.sqrt(np.sum(np.outer(errors, errors) * CORR)) / len(H)
    clo, chi = H.mean() + np.array([-1, 1]) * critical * clock_sigma
    vlo, vhi = clo / qhi, chi / qlo
    return dict(
        kinematic=acceleration_checks(z, kinds, observed, cov),
        radial_shape=shape,
        transition_z=(2 / shape["mu"]) ** (1 / 3) - 1,
        clock_windows=Z.tolist(),
        observed_window_rates=H.tolist(),
        level202_forecast_window_rates=(screen * scale).tolist(),
        clock_mean=H.mean(),
        clock_mean_standard_error=clock_sigma,
        inferred_vacuum_rate=H.mean() / scale.mean(),
        conservative_95_percent_vacuum_interval=[vlo, vhi],
        compatible_adjacent_levels={
            str(n): bool(vlo <= screen * (2.0 ** (202 - n)) <= vhi) for n in (201, 202, 203)
        },
    )


def run():
    z, kinds, dr2, updated = read_bao()
    h = float(screen_report()["level202"]["H_dS_s_minus_1"]) * MPC_KM
    report = comparison(z, kinds, dr2, h)
    # Coasting saturates each single-bin bound for any acoustic scale. One
    # change in the expansion shape (pure de Sitter) violates all six.
    test = np.zeros(z.shape)
    radial = kinds == "DH_over_rs"
    transverse = kinds == "DM_over_rs"
    test[radial] = 40 / (1 + z[radial])
    test[transverse] = 40 * np.log1p(z[transverse])
    if (
        max(
            abs(row["linear_contrast"])
            for row in acceleration_checks(z, kinds, test, dr2[1])["pairs"]
        )
        > 1e-12
    ):
        raise ValueError("Coasting control failed")
    test[radial] = 40
    test[transverse] = 40 * z[transverse]
    if (
        min(
            row["linear_contrast"]
            for row in acceleration_checks(z, kinds, test, dr2[1])["pairs"]
        )
        <= 0
    ):
        raise ValueError("Accelerated control failed")
    other = ratio_shape(z, kinds, 2 * dr2[0], 4 * dr2[1], norm.isf(0.025 / 2))
    if not np.allclose(other["mu_interval"], report["radial_shape"]["mu_interval"]):
        raise ValueError("Acoustic rescaling affected the inferred shape")
    return dict(
        sources=dict(
            bao="https://arxiv.org/abs/2503.14738",
            clocks="https://arxiv.org/abs/2511.02730",
            alternative_forest="https://arxiv.org/abs/2607.27410",
        ),
        bao_file_sha256=BAO_FILES,
        clock_paper_sha256=PDF_SHA,
        H_unit="km/s/Mpc",
        level202_conditional_rate=h,
        original_DR2=report,
        replacement_forest=comparison(z, kinds, updated, h),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        OUTPUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        expected = json.loads(OUTPUT.read_text())

        def matches(a, b):
            if isinstance(a, dict):
                return a.keys() == b.keys() and all(matches(a[k], b[k]) for k in a)
            if isinstance(a, list):
                return len(a) == len(b) and all(matches(x, y) for x, y in zip(a, b))
            if isinstance(a, float):
                return np.isclose(a, b, rtol=1e-9, atol=1e-10)
            return a == b

        if not matches(expected, result):
            raise SystemExit("Published comparison changed")
    print(
        "Verified six BAO sign comparisons and the ruler-free vacuum interval on both releases."
    )
