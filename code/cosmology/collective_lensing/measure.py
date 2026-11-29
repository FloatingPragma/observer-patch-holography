"""Compare the projected independent-pool field with ACT convergence bandpowers."""

import argparse
from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PAID = ROOT / "code/cosmology/paid_trail_bao"
LAB = (
    ROOT
    / "model/experiments/interval_echo_shell_flux/product_address/green_response/material_recoil/overlap_source/native_boundary/stock/aperture"
)
C = 299792.458
H = 0.6736
OMEGA_M = 0.1430
OMEGA_R = 0.0000418
ZSTAR = 1089.92


def population(n, w, alpha, beta, gamma):
    """Exact binomial indicator/count moment identities, evaluated in float."""
    d = alpha * 48 * n + gamma
    active = -math.expm1(n * math.log1p(-w))
    count = n * w
    mean = d * active + beta * count
    variance = (
        d * d * active * (1 - active)
        + 2 * d * beta * count * (1 - active)
        + beta * beta * count * (1 - w)
    )
    return active, mean, variance


def background(order):
    """Flat background and the explicitly declared smooth-radiation growth ODE."""
    om, radiation = OMEGA_M / H**2, OMEGA_R / H**2
    vacuum = 1 - om - radiation
    umax = math.log1p(ZSTAR)
    node, weight = np.polynomial.legendre.leggauss(order)
    u = (node + 1) * umax / 2
    weight = weight * umax / 2

    def e2(a):
        return om / a**3 + radiation / a**4 + vacuum

    distance = solve_ivp(
        lambda u, _: [C / (100 * H) * math.exp(u) / math.sqrt(e2(math.exp(-u)))],
        [0, umax],
        [0.0],
        dense_output=True,
        rtol=1e-11,
        atol=1e-9,
    )
    assert distance.success
    chi = distance.sol(u)[0]
    last = float(distance.sol(umax)[0])
    amin = math.exp(-umax)
    aeq = radiation / om

    def rhs(x, state):
        a = math.exp(x)
        den = e2(a)
        slope = (-3 * om / a**3 - 4 * radiation / a**4) / (2 * den)
        return [state[1], -(2 + slope) * state[1] + 1.5 * om / a**3 / den * state[0]]

    growth = solve_ivp(
        rhs,
        [-umax, 0],
        [amin + 2 * aeq / 3, amin],
        dense_output=True,
        rtol=1e-11,
        atol=1e-13,
    )
    assert growth.success
    g = growth.sol(-u)[0] / growth.sol(0)[0]
    dchi = C / (100 * H) * np.exp(u) / np.sqrt(e2(np.exp(-u))) * weight
    gain = (1.5 * OMEGA_M * 100**2 / C**2) ** 2
    common = gain * dchi * np.exp(2 * u) * (1 - chi / last) ** 2
    return (
        chi,
        {"frozen": common, "growth": common * g * g},
        dict(
            chi_star_mpc=last,
            growth_at_zstar=float(growth.sol(-umax)[0] / growth.sol(0)[0]),
        ),
    )


def angular_window(q, order):
    """Orientation average of the squared Fourier amplitude of a unit cube."""
    node, weight = np.polynomial.legendre.leggauss(order)
    mu = (node + 1) / 2
    azimuth = (node + 1) * np.pi / 4
    ww = np.outer(weight / 2, weight / 2).ravel()
    transverse = np.sqrt(1 - mu[:, None] ** 2)
    directions = np.stack(
        np.broadcast_arrays(
            transverse * np.cos(azimuth), transverse * np.sin(azimuth), mu[:, None]
        ),
        axis=-1,
    ).reshape(-1, 3)
    q = np.asarray(q)
    result = np.empty(q.shape)
    for start in range(0, q.size, 64):
        part = q[start : start + 64, None, None] * directions[None, :, :] / (2 * np.pi)
        result[start : start + 64] = np.prod(np.sinc(part) ** 2, axis=2) @ ww
    return result


def window_table(order):
    q = np.unique(np.r_[np.linspace(0, 20, 2001), np.linspace(20, 200, 901)])
    return q, angular_window(q, order)


def project(ell, side, chi, weight, table):
    q = np.outer(ell + 0.5, side / chi)
    window = np.interp(q, *table, right=0)
    predicted = window @ weight
    # For q>Q, one Cartesian direction has absolute cosine >=1/sqrt(3),
    # so every cube Fourier power is <=12/q^2. This retains a tail bound.
    tail = np.where(q > table[0][-1], 12 / np.maximum(q, 1) ** 2, 0) @ weight
    return predicted, tail


def support_lower(ell, radius, chi, weight):
    """Jensen and sinc monotonicity for any positive density inside a ball."""
    q = np.outer(ell + 0.5, radius / chi)
    lower = np.where(q < np.pi, np.sinc(q / np.pi) ** 2, 0)
    return lower @ weight


def fit_amplitude(y, precision, shape):
    scale = float(max(0, y @ precision @ shape / (shape @ precision @ shape)))
    residual = y - scale * shape
    return dict(
        amplitude=scale,
        covariance_distance=float(residual @ precision @ residual),
        predicted=(scale * shape).tolist(),
    )


def best_support_contrast(y, covariance, lower, upper):
    """A pair contrast separates every common-amplitude bin interval."""
    best = None
    for i in range(len(y)):
        for j in range(len(y)):
            if i == j:
                continue
            # All admissible means obey m_j >= (lower_j/upper_i)*m_i.
            ratio = lower[j] / upper[i]
            w = np.zeros(len(y))
            w[i] = ratio
            w[j] = -1
            surplus = float(w @ y)
            variance = float(w @ covariance @ w)
            bound = max(0, surplus) ** 2 / variance
            if best is None or bound > best["covariance_distance_lower"]:
                best = dict(
                    first_bin=i,
                    second_bin=j,
                    minimum_ratio=float(ratio),
                    contrast=surplus,
                    variance=variance,
                    covariance_distance_lower=bound,
                )
    return best


def load_data():
    provenance = json.loads((HERE / "provenance.json").read_text())
    for original, record in provenance["members"].items():
        assert (
            sha256((HERE / "data" / record["file"]).read_bytes()).hexdigest()
            == record["sha256"]
        ), original
    data = HERE / "data"
    y = np.loadtxt(data / "clkk_bandpowers_act.txt")[2:-6]
    bins = np.loadtxt(data / "binning_matrix_act.txt")[2:-6]
    covariance = np.loadtxt(data / "covmat_act_cmbmarg.txt")[2:-6, 2:-6]
    hartlap = (792 - len(y) - 2) / (792 - 1)
    effective = covariance / hartlap
    # Validate every reduction against the pinned official lens-only reader.
    spec = importlib.util.spec_from_file_location(
        "official_act_lensing", data / "act_dr6_lenslike.py"
    )
    official = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(official)
    supplied = official.load_data(
        "act_baseline",
        ddir=str(data),
        lens_only=True,
        like_corrections=False,
        nsims_act=792,
        trim_lmax=bins.shape[1] - 2,
    )
    assert np.array_equal(supplied["data_binned_clkk"], y)
    assert np.array_equal(supplied["binmat_act"], bins)
    assert np.array_equal(supplied["cov"], covariance)
    assert np.allclose(supplied["cinv"], np.linalg.inv(effective), rtol=1e-13, atol=0)
    assert np.all(bins >= 0), "Support inequalities require nonnegative band windows"
    return y, bins, effective, supplied


def run(order=512, angular=96):
    y, bins, cov, official_data = load_data()
    ell = np.arange(bins.shape[1], dtype=float)
    precision = np.linalg.inv(cov)
    centers = bins @ ell
    chi, kernels, background_record = background(order)
    table = window_table(angular)
    source = json.loads((PAID / "pooled_ordinary.json").read_text())["homogeneous"]
    lab = json.loads((LAB / "collective_relay_lab.json").read_text())
    coefficients = [float(Fraction(x)) for x in lab["ordinary_coefficients"]]
    source_fraction = 0.1200 / OMEGA_M
    panels = {}
    for label, rec in source["tests"].items():
        p, n, side = (
            rec["filling"],
            rec["inferred_tiles"],
            rec["inferred_side_kpc"] / 1000,
        )
        w = 6 * p * p * (1 - p) ** 2 * 448 / 2110
        active, mean, variance = population(n, w, *coefficients)
        power = source_fraction**2 * variance / mean**2 * side**3
        eta = (1 - active) * mean**2 / (active * (variance + mean**2))
        radius = math.sqrt(3) * side / 2
        d = coefficients[0] * 48 * n + coefficients[2]
        compactness = (
            3 * 0.1200 * (100 / C) ** 2 * side**3 / (4 * np.pi * radius * active)
        )
        compactness_min = compactness * active * (d + coefficients[1] * n) / mean
        full_volume = 4 * np.pi / 3 * background_record["chi_star_mpc"] ** 3
        count = full_volume * active / side**3
        nlo = math.floor(
            4
            * np.pi
            / 3
            * max(0, background_record["chi_star_mpc"] - math.sqrt(3) * side) ** 3
            / side**3
        )
        nhi = math.ceil(
            4
            * np.pi
            / 3
            * (background_record["chi_star_mpc"] + math.sqrt(3) * side) ** 3
            / side**3
        )
        panel = dict(
            side_mpc=side,
            pool_opportunities=n,
            activation_probability=active,
            positive_profile_lower_factor=eta,
            unwindowed_total_power_mpc3=power,
            finite_source_diagnostics=dict(
                active_pool_number_density_mpc_minus3=active / side**3,
                expected_active_pools_to_last_scattering=count,
                ACT_area_scaled_expected_pools=0.23 * count,
                mean_active_compactness_2GM_over_c2R=compactness,
                minimum_active_compactness_2GM_over_c2R=compactness_min,
                zero_active_full_volume_log_probability_interval=[
                    nhi * math.log1p(-active),
                    nlo * math.log1p(-active),
                ],
                weak_field_projection_requires_compactness_much_less_than_one=True,
            ),
            branches={},
        )
        for branch, weight in kernels.items():
            projected, tail = project(ell, side, chi, weight, table)
            predicted = bins @ (power * projected)
            residual = y - predicted
            radius = math.sqrt(3) * side / 2
            lower = eta * (bins @ support_lower(ell, radius, chi, weight))
            upper = bins @ np.full_like(ell, weight.sum())
            panel["branches"][branch] = dict(
                mean_calibrated_prediction=predicted.tolist(),
                mean_calibrated_covariance_distance=float(
                    residual @ precision @ residual
                ),
                free_amplitude_fit=fit_amplitude(y, precision, predicted),
                tail_upper=(bins @ (power * tail)).tolist(),
                any_nonnegative_profile_inside_pool=best_support_contrast(
                    y, cov, lower, upper
                ),
            )
        panels[label] = panel
    # Independent control; the supplied file stores [l(l+1)]^2 Cphi/(2pi).
    raw = np.loadtxt(HERE / "data/cosmo2017_10K_acc3_lenspotentialCls.dat")
    assert raw.shape[1] >= 6
    fid = np.zeros(len(ell))
    ls = raw[:, 0].astype(int)
    valid = ls < len(ell)
    fid[ls[valid]] = raw[valid, 5] * 2 * np.pi / 4
    reference = fit_amplitude(y, precision, bins @ fid)
    spec = importlib.util.spec_from_file_location(
        "official_act_lensing", HERE / "data/act_dr6_lenslike.py"
    )
    official = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(official)
    likelihood = official.generic_lnlike(
        official_data,
        ell,
        reference["amplitude"] * fid,
        ell,
        np.zeros_like(ell),
        np.zeros_like(ell),
        np.zeros_like(ell),
        np.zeros_like(ell),
        trim_lmax=len(ell) - 2,
    )
    assert math.isclose(
        -2 * likelihood, reference["covariance_distance"], rel_tol=2e-14, abs_tol=1e-12
    )
    reference["official_minus_two_loglike"] = float(-2 * likelihood)
    threshold = float(chi2.ppf(0.95, len(y)))
    required = {}
    eta_min = min(p["positive_profile_lower_factor"] for p in panels.values())
    for branch, weight in kernels.items():
        upper = bins @ np.full_like(ell, weight.sum())

        def contrast(radius):
            lower = eta_min * (bins @ support_lower(ell, radius, chi, weight))
            return best_support_contrast(y, cov, lower, upper)[
                "covariance_distance_lower"
            ]

        lo, hi = 0.001, 10000.0
        if contrast(lo) > threshold and contrast(hi) < threshold:
            crossing = brentq(
                lambda radius: contrast(radius) - threshold, lo, hi, xtol=1e-5
            )
            required[branch] = dict(
                radius_mpc_necessary_at_nominal_joint_95=crossing,
                positive_profile_lower_factor=eta_min,
                threshold=threshold,
                contrast_at_lower_radius=contrast(crossing * (1 - 1e-6)),
                contrast_at_upper_radius=contrast(crossing * (1 + 1e-6)),
            )
    inputs = [
        Path(__file__),
        HERE / "PROTOCOL.md",
        HERE / "PROOF.md",
        HERE / "provenance.json",
        PAID / "pooled_ordinary.json",
        LAB / "collective_relay_lab.json",
    ]
    lineage = {
        p.relative_to(ROOT).as_posix(): sha256(p.read_bytes()).hexdigest()
        for p in inputs
    }
    return dict(
        sha256=lineage,
        scope="Conditional projection of independent collective source pools; retrospective ACT-only shape comparison.",
        parameters=dict(
            h=H,
            physical_matter_density=OMEGA_M,
            physical_radiation_density=OMEGA_R,
            zstar=ZSTAR,
            source_fraction=source_fraction,
            line_of_sight_order=order,
            orientation_order=angular,
        ),
        background=background_record,
        ACT=dict(
            bins=len(y),
            centers=centers.tolist(),
            observed=y.tolist(),
            effective_covariance=cov.tolist(),
            reference_fit=reference,
            nsims=792,
            hartlap=(792 - len(y) - 2) / (792 - 1),
            covariance_scope="Published fiducial lens-only Gaussian compression; source-specific sky covariance and reconstruction response are not computed.",
            unconditional_alternate_sky_exclusion_claim=False,
        ),
        models=panels,
        finite_support_requirement=required,
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--order", type=int, default=512)
    cli.add_argument("--angular", type=int, default=96)
    args = cli.parse_args()
    result = run(args.order, args.angular)
    if args.write:
        (HERE / "results.json").write_text(
            json.dumps(result, indent=2, allow_nan=False) + "\n"
        )
    else:
        old = json.loads((HERE / "results.json").read_text())
        assert old == result
    print(
        json.dumps(
            dict(
                reference=result["ACT"]["reference_fit"]["covariance_distance"],
                best_free_amplitude=min(
                    p["branches"]["growth"]["free_amplitude_fit"]["covariance_distance"]
                    for p in result["models"].values()
                ),
                finite_support=result["finite_support_requirement"],
            )
        )
    )


if __name__ == "__main__":
    main()
