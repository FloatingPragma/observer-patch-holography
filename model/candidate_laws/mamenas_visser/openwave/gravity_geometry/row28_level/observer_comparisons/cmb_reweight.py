"""Apply a spectral-emitter BAO likelihood to the full released CMB-only posterior."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, minimize_scalar
from scipy.special import logsumexp

from readouts import C, C_KMS, KIND, SN_B, SN_SIG, VAC, Y, Z

HERE = Path(__file__).resolve().parent
BS = np.linspace(0.90, 1.10, 101)
NODES, WG = leggauss(16)
NODES, WG = (1 + NODES) / 2, WG / 2
PRECISION = np.linalg.inv(C)


def distances(b, h, ol, om, rd):
    s, locations = np.unique(Z, return_inverse=True)
    z = np.expm1(b * np.log1p(s))
    u = 1 + z[:, None] * NODES
    rad = 1 - ol - om

    def inv_e(cube, fourth):
        return (1 + om[:, None] * (cube - 1) + rad[:, None] * (fourth - 1)) ** -0.5

    ir = inv_e(u.ravel() ** 3, u.ravel() ** 4).reshape(len(h), len(s), len(NODES))
    norm = (C_KMS / (h * rd))[:, None]
    dm = norm * z * (ir @ WG)
    dh = norm * b * (1 + s) ** (b - 1) * inv_e((1 + z) ** 3, (1 + z) ** 4)
    dv = np.cbrt(s * dm**2 * dh)
    return np.select(
        [KIND == "DM_over_rs", KIND == "DH_over_rs", KIND == "DV_over_rs"],
        [dm[:, locations], dh[:, locations], dv[:, locations]],
        default=np.nan,
    )


def cmb_columns():
    raw = gzip.decompress((HERE / "cmb_only.txt.gz").read_bytes())
    parts = raw.splitlines()
    names = parts[0].decode().lstrip("#").split()
    cols = dict(zip(names, np.loadtxt(parts[1:], unpack=True), strict=True))
    return cols, hashlib.sha256(raw).hexdigest()


def log_likelihood(cols):
    arrays = [cols[k] for k in ["H0", "omegal", "omegam", "rdrag"]]
    n = len(arrays[0])
    out = np.empty((n, len(BS)))
    for start in range(0, n, 1024):
        selected = slice(start, start + 1024)
        data = [v[selected] for v in arrays]
        for i, b in enumerate(BS):
            error = distances(b, *data) - Y
            out[selected, i] = -0.5 * np.einsum("ij,jk,ik->i", error, PRECISION, error)
    return out


def effective(weights):
    return float(weights.sum() ** 2 / (weights @ weights))


def posterior(logweights, values, target):
    w = np.exp(logweights - logweights.max())
    mean = np.average(values, weights=w)
    sd = np.average((values - mean) ** 2, weights=w) ** 0.5
    index = values.argsort()
    cdf = np.cumsum(w[index])
    endpoints = values[index[np.searchsorted(cdf, cdf[-1] * np.array([0.025, 0.975]))]]
    return dict(
        mean=mean,
        sd=sd,
        level202_offset_sd=(target - mean) / sd,
        central95=endpoints.tolist(),
        weight_ESS=effective(w),
    )


def exponent_fit(grid, lnl):
    curve = CubicSpline(grid, -2 * (lnl - lnl.max()))
    lo, hi = grid[0], grid[-1]
    opt = minimize_scalar(
        curve, bounds=(lo, hi), method="bounded", options={"xatol": 1.0e-11}
    )
    assert opt.success and lo + 0.015 < opt.x < hi - 0.015

    def limits(cost):
        return [
            brentq(lambda b: curve(b) - opt.fun - cost, lo, opt.x),
            brentq(lambda b: curve(b) - opt.fun - cost, opt.x, hi),
        ]

    return dict(
        best=opt.x,
        interval_68=limits(1),
        interval_95=limits(3.841459),
        identity_minus_best_cost=float(curve(1) - opt.fun),
        ratio_at_s1=2 ** (opt.x - 1),
    )


def run():
    cols, digest = cmb_columns()
    lnl = log_likelihood(cols)
    lv = np.log(cols["weight"])
    h = cols["H0"] * np.sqrt(cols["omegal"])
    comparison = json.loads((HERE.parent / "posterior.json").read_text())
    target = comparison["level202"]
    amplitude = target * (h / VAC) ** 2
    ordinary = posterior(lv + lnl[:, 50], amplitude, target)
    keep = np.ones(len(h), dtype=bool)
    for index in range(1, 5):
        members = np.flatnonzero(cols["chain"] == index)
        keep[members[: len(members) // 4]] = False
    ordinary["last_three_quarters_per_chain"] = posterior(
        (lv + lnl[:, 50])[keep], amplitude[keep], target
    )
    assert BS[50] == 1
    official = comparison["combined"]
    mean_difference = (ordinary["mean"] - official["mean"]) / official[
        "standard_deviation"
    ]
    sd_ratio = ordinary["sd"] / official["standard_deviation"]
    assert abs(mean_difference) < 0.16 and abs(sd_ratio - 1) < 0.15
    sn_log = -0.5 * ((BS - SN_B) / SN_SIG) ** 2
    # As a sensitivity test, regard DES's potential population effect as a
    # positive bias drawn uniformly from zero to its stated likely upper bound.
    possible_bias = 0.010 * NODES
    bounded_sn = logsumexp(
        np.log(WG) - 0.5 * ((BS[:, None] + possible_bias - SN_B) / 0.005) ** 2, axis=1
    )
    quadrature = np.ones(len(BS))
    quadrature[[0, -1]] = 0.5
    branches = {}
    for name, ext in [
        ("BAO_and_CMB", np.zeros(len(BS))),
        ("plus_DES_width", sn_log),
        ("plus_DES_width_uniform_positive_population_bias", bounded_sn),
    ]:
        weighted = lnl + ext + np.log(quadrature)
        integrated = logsumexp(weighted, axis=1)
        stats = posterior(lv + integrated, amplitude, target)
        stats["last_three_quarters_per_chain"] = posterior(
            (lv + integrated)[keep], amplitude[keep], target
        )
        marginal_b = logsumexp(lv[:, None] + lnl + ext, axis=0)
        stats["b_at_free_vacuum"] = exponent_fit(BS, marginal_b)
        stats["marginal_likelihood_ratio_free_to_identity_uniform_prior"] = float(
            np.exp(logsumexp(marginal_b + np.log(quadrature)) - marginal_b[50])
            * (BS[1] - BS[0])
            / (BS[-1] - BS[0])
        )
        bz = lv[:, None] + weighted
        stats["b_edge_probability_first_last_two_grid_points"] = float(
            np.exp(logsumexp(bz[:, [0, 1, -2, -1]]) - logsumexp(bz))
        )
        halfweights = np.ones(51)
        halfweights[[0, -1]] = 0.5
        coarse = posterior(
            lv + logsumexp(lnl[:, ::2] + ext[::2] + np.log(halfweights), axis=1),
            amplitude,
            target,
        )
        stats["double_grid_step_shift_in_mean"] = coarse["mean"] - stats["mean"]
        branches[name] = stats
    conditioning = {}
    for width in [0.025, 0.05, 0.1, 0.2]:
        kernel = lv - 0.5 * ((h - VAC) / width) ** 2
        marginal = logsumexp(kernel[:, None] + lnl, axis=0)
        base = exponent_fit(BS, marginal)
        joint = exponent_fit(BS, marginal + sn_log)
        mid = np.argmin(abs(BS - base["best"]))
        wk = kernel + lnl[:, mid]
        chains = []
        for j in range(1, 5):
            select = cols["chain"] == j
            curve = logsumexp(kernel[select, None] + lnl[select], axis=0)
            chains.append(exponent_fit(BS, curve)["best"])
        conditioning[str(width)] = dict(
            BAO_and_full_CMB=base,
            plus_DES_width=joint,
            plus_DES_width_uniform_positive_population_bias=exponent_fit(
                BS, marginal + bounded_sn
            ),
            best_b_by_input_chain=chains,
            weight_ESS_at_nearest_best_grid=effective(np.exp(wk - wk.max())),
            common_vs_separate_width_cost=float(
                -2
                * (
                    CubicSpline(BS, marginal + sn_log)(joint["best"])
                    - CubicSpline(BS, marginal)(base["best"])
                )
            ),
        )
    # Full neutrino thermodynamics versus treating the low-redshift neutrino mass
    # as dust. On the same chain rows all dimensionless BAO readings must agree.
    from acoustic_geometry import predictions, radiation_neutrinos

    check = []
    for j in np.linspace(0, len(h) - 1, 5, dtype=int):
        p = [cols[k][j : j + 1] for k in ["H0", "omegal", "omegam", "rdrag"]]
        wbc = (p[0][0] / 100) ** 2 * (1 - p[1][0]) - radiation_neutrinos()
        for b in [0.96, 1.0]:
            # The same total matter suffices for late distances. CAMB's predicted
            # physical drag can differ with baryon fraction, so use the row's ruler.
            cam, _, obs = predictions(0.02223, wbc, h[j], b)
            cam = cam * obs["rdrag_Mpc"] / p[3][0]
            check.append(float(np.max(np.abs(distances(b, *p)[0] / cam - 1))))
    assert max(check) < 0.00003
    return dict(
        source_columns_sha256=digest,
        rows=len(h),
        spectral_b_prior=[float(BS[0]), float(BS[-1])],
        b_grid_step=BS[1] - BS[0],
        identity=ordinary,
        reproduce_official_mean_in_units_of_posterior_sd=mean_difference,
        reproduce_official_sd_ratio=sd_ratio,
        CAMB_relative_distance_error_max=max(check),
        free_b=branches,
        level_conditioned_by_HLambda_kernel_km_s_Mpc=conditioning,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    out = json.loads(json.dumps(run()), parse_float=lambda s: float(f"{float(s):.9g}"))
    dest = HERE / "cmb-reweight.json"
    if args.write:
        dest.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    elif json.loads(dest.read_text()) != out:
        raise ValueError("CMB-only reweighting result changed")
    print(
        "Verified the full CMB-only reweighting, official joint-chain recovery and conditional clock fits."
    )
