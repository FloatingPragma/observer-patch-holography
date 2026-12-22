"""Compare the screen on raw acoustic distances, on common CMB draws and on original SDSS fits."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq, minimize_scalar
from scipy.special import logsumexp, ndtr

from acquire_surveys import SETS, SDSS_BLOCKS

HERE = Path(__file__).resolve().parent
DATA = HERE / "tables"
K = 3 * (1.616255e26 * 1000 / (3.0856775814913673e22 * 299792458.0)) ** 2
C_LIGHT = 299792.458
TARGET = float(json.loads((HERE.parent / "posterior.json").read_bytes())["level202"])
RATE = (TARGET / K) ** 0.5
NAMES = ("BGS", "LRG1", "LRG2", "LRG3+ELG1", "ELG2", "QSO", "Lyman-alpha")


def table(path):
    with gzip.open(path, "rt") as f:
        labels = next(f).lstrip("#").split()
        vals = np.loadtxt(f, ndmin=2)
    return dict(zip(labels, vals.T, strict=True))


def distance_block(prefix):
    rows = np.asarray(
        [
            line.split()
            for line in (DATA / (prefix + "-mean.txt")).read_text().splitlines()
            if line.strip() and not line.lstrip().startswith("#")
        ]
    )
    obs = [(float(z), kind) for z, value, kind in rows]
    return (
        obs,
        rows[:, 1].astype(float),
        np.loadtxt(DATA / (prefix + "-cov.txt"), ndmin=2),
    )


def distances(cols, obs, order=16):
    zarr = np.array([a for a, b in obs])
    z, loc = np.unique(zarr, return_inverse=True)
    x, w = leggauss(order)
    a = 1 + z[:, None] * (x + 1) / 2
    hz = 1 + z
    kinds = np.array([b for a, b in obs])
    results = []
    for first in range(0, len(cols["H0"]), 2048):
        rows = slice(first, first + 2048)
        om = cols["omegam"][rows, None]
        rad = 1 - cols["omegal"][rows, None] - om
        norm = C_LIGHT / (cols["H0"][rows, None] * cols["rdrag"][rows, None])

        def inv_e(v):
            return 1 / np.sqrt(1 + om * (v**3 - 1) + rad * (v**4 - 1))

        integral = inv_e(a.ravel()).reshape(-1, len(z), order) @ (w / 2)
        dm = norm * integral * z
        dh = norm * inv_e(hz)
        dv = np.cbrt(z * dm**2 * dh)
        assert set(kinds) <= {"DM_over_rs", "DH_over_rs", "DV_over_rs"}
        results.append(
            np.where(
                kinds == "DM_over_rs",
                dm[:, loc],
                np.where(kinds == "DH_over_rs", dh[:, loc], dv[:, loc]),
            )
        )
    return np.concatenate(results)


def magnitude(c):
    return K * c["H0"] ** 2 * c["omegal"]


def simple(vals, w):
    total = w.sum()
    mean = np.average(vals, weights=w)
    sd = np.sqrt(np.average((vals - mean) ** 2, weights=w))
    ii = vals.argsort()
    quant = vals[ii[np.searchsorted(w[ii].cumsum(), [0.025 * total, 0.975 * total])]]
    return {
        "rows": len(vals),
        "mean": float(mean),
        "sd": float(sd),
        "offset_sd": float((TARGET - mean) / sd),
        "central95": quant.tolist(),
        "weight_fraction_below_screen": float(w[vals <= TARGET].sum() / total),
        "row_weight_ESS": float(total**2 / (w @ w)),
    }


def weights(lw):
    return np.exp(lw - lw.max())


def summary(cols, chi=None):
    vals = magnitude(cols)
    logw = np.log(cols["weight"])
    if chi is not None:
        logw -= chi / 2
    w = weights(logw)
    out = simple(vals, w)
    keep = np.ones(len(w), bool)
    splits = []
    for n in range(1, 5):
        a = np.flatnonzero(cols["chain"] == n)
        assert len(a) > 0
        keep[a[: len(a) // 4]] = False
        splits.append(simple(vals[a], w[a])["offset_sd"])
    out["offset_by_chain"] = splits
    out["last_three_quarters"] = simple(vals[keep], w[keep])
    return out


def chisq(pred, y, cov):
    r = pred - y
    return np.einsum("ij,jk,ik->i", r, np.linalg.inv(cov), r)


def compare_des(q):
    q = q[:, 0]
    alpha = q * (147.8 / (1627.70 * (1 + 0.851)))
    out = {}
    for tag in ("all", "masked"):
        grid = np.loadtxt(
            DATA / f"des-{tag}.csv", delimiter=",", skiprows=1, usecols=(0, 1)
        )
        assert np.all(np.diff(grid[:, 0]) > 0)
        chi = np.interp(alpha, *grid.T)
        out[tag] = (
            chi,
            grid[np.argmin(grid[:, 1]), 0],
            int(np.sum((alpha < grid[0, 0]) | (alpha > grid[-1, 0]))),
        )
    return out


def desi_blocks():
    obs, y, cov = distance_block("desi-0")
    groups = []
    combined = np.zeros_like(cov)
    for i, name in enumerate(NAMES, 1):
        ks, yy, cc = distance_block(f"desi-{i}")
        idx = [obs.index(k) for k in ks]
        printed = np.array([float(f"{v:.8e}") for v in cc.ravel()]).reshape(cc.shape)
        if not np.array_equal(yy, y[idx]) or not np.array_equal(
            printed, cov[np.ix_(idx, idx)]
        ):
            raise ValueError(f"Separate tracer release differs at {name}")
        combined[np.ix_(idx, idx)] = printed
        groups.append(idx)
    assert sorted(i for ids in groups for i in ids) == list(range(len(obs)))
    if not np.array_equal(combined, cov):
        raise ValueError("Cross-tracer covariance requires conditional prediction")
    return obs, y, cov, groups


def conditioned(cols, pred, y, cov, groups, by_tracer, width):
    h = cols["H0"] * np.sqrt(cols["omegal"])
    lw = np.log(cols["weight"]) - 0.5 * ((h - RATE) / width) ** 2
    total = np.sum(by_tracer, axis=0)
    p = {}
    for name, idx, chi in zip(NAMES, groups, by_tracer):
        w = weights(lw - 0.5 * (total - chi))
        quant = []
        for j in idx:
            # The public covariance is block-diagonal between tracer populations.
            lo = np.average(ndtr((y[j] - pred[:, j]) / cov[j, j] ** 0.5), weights=w)
            quant.append(float(2 * min(lo, 1 - lo)))
        p[name] = quant
    precision = np.linalg.inv(cov)
    res = pred - y
    a = np.einsum("ij,jk,ik->i", pred, precision, pred)
    b = np.einsum("ij,jk,ik->i", pred, precision, res)

    def cost(u):
        return -2 * logsumexp(lw - 0.5 * (total + 2 * u * b + u * u * a))

    opt = minimize_scalar(
        cost, method="bounded", bounds=(-0.1, 0.1), options={"xatol": 1e-12}
    )
    assert opt.success
    lo, hi = [
        brentq(lambda v: cost(v) - opt.fun - 1, *bounds)
        for bounds in ((-0.1, opt.x), (opt.x, 0.1))
    ]
    return {
        "held_coordinate_two_sided_tail": p,
        "bonferroni_minimum_adjusted_tail": min(
            1, 13 * min(min(a) for a in p.values())
        ),
        "common_prediction_scale_shift": float(opt.x),
        "profile_68": [lo, hi],
        "cost_gain_against_fixed_scale": float(cost(0) - opt.fun),
        "conditional_kernel_row_ESS": simple(magnitude(cols), weights(lw))[
            "row_weight_ESS"
        ],
    }


def rounded(v):
    if isinstance(v, dict):
        return {k: rounded(w) for k, w in v.items()}
    if isinstance(v, list):
        return [rounded(w) for w in v]
    if isinstance(v, (float, np.floating)):
        return float(f"{v:.9g}")
    return v


def run():
    obs, y, cov, groups = desi_blocks()
    cmb = table(HERE.parent / "observer_comparisons/cmb_only.txt.gz")
    joint = table(DATA / "joint-likelihood.txt.gz")
    for cols in (cmb, joint):
        assert np.all(cols["weight"] > 0) and set(cols["chain"]) == {1, 2, 3, 4}
    preds = distances(cmb, obs)
    recon = distances(joint, obs)
    residual = chisq(recon, y, cov) - joint["chi2__BAO"]
    quadratic = {
        "max_absolute_difference": float(abs(residual).max()),
        "weighted_rms": float(np.average(residual**2, weights=joint["weight"]) ** 0.5),
    }
    quadratic["max_minus_min"] = float(np.ptp(residual))
    quadratic["converged_16_vs_32_nodes_max_fractional"] = float(
        np.max(
            abs(
                distances({k: v[::1319] for k, v in joint.items()}, obs, 32)
                / recon[::1319]
                - 1
            )
        )
    )
    # Keep the actual outlier control by reversing radial and transverse labels only for Ly-alpha.
    wrong = recon.copy()
    wrong[:, groups[-1]] = recon[:, groups[-1][::-1]]
    quadratic["minimum_wrong_label_chi2_minus_original"] = float(
        np.min(chisq(wrong, y, cov) - joint["chi2__BAO"])
    )
    by = [chisq(preds[:, idx], y[idx], cov[np.ix_(idx, idx)]) for idx in groups]
    total = np.sum(by, axis=0)
    assert np.max(abs(total - chisq(preds, y, cov))) < 1e-8
    ordinary = summary(cmb, total)
    released = summary(joint)
    keep = {s: summary(cmb, total - v) for s, v in zip(NAMES, by)}
    single = {s: summary(cmb, v) for s, v in zip(NAMES, by)}
    sds = []
    for name in SDSS_BLOCKS:
        ks, yy, cc = distance_block("sdss-" + name)
        sds.append(chisq(distances(cmb, ks), yy, cc))
    de = compare_des(distances(cmb, [(0.851, "DM_over_rs")]))
    full_y6, masked = de["all"][0], de["masked"][0]
    alternative = {
        "SDSS_eight_gaussian_distances": summary(cmb, np.sum(sds, axis=0)),
        "DES_full_angular_profile": summary(cmb, full_y6),
        "DES_DR2_footprint_removed": summary(cmb, masked),
        "DESI_plus_DES_DR2_footprint_removed": summary(cmb, total + masked),
    }
    forest = json.loads((DATA / "desi-lya-2026.json").read_bytes())
    fm, sm = forest["DM_over_rd"]
    fh, sh = forest["DH_over_rd"]
    cross = forest["correlation"] * sm * sh
    forest_chi = chisq(
        distances(cmb, [(forest["z"], "DM_over_rs"), (forest["z"], "DH_over_rs")]),
        np.array([fm, fh]),
        np.array([[sm**2, cross], [cross, sh**2]]),
    )
    alternative["DESI_replacing_Lyman_alpha_with_2026_full_shape"] = summary(
        cmb, total - by[-1] + forest_chi
    )
    alternative["DESI_2026_Lyman_alpha_and_masked_DES"] = summary(
        cmb, total - by[-1] + forest_chi + masked
    )
    bundles = {name: summary(table(DATA / (name + ".txt.gz"))) for name in SETS}
    # A bounded offline program uses these exact, reproducible likelihood ordinates for every CMB row.
    ordinates = np.column_stack([*by, np.sum(sds, axis=0), full_y6, masked, forest_chi])
    root = {
        "level202_in_1e_122": TARGET,
        "vacuum_rate_km_s_Mpc": RATE,
        "CMB_only": summary(cmb),
        "DESI_reweighted": ordinary,
        "DESI_released": released,
        "reconstructed_survey_likelihood": quadratic,
        "separate_tables_reassemble_at_combined_print_precision": True,
        "largest_unrounded_covariance_entry_difference": max(
            float(np.max(abs(distance_block(f"desi-{i}")[2] - cov[np.ix_(idx, idx)])))
            for i, idx in enumerate(groups, 1)
        ),
        "leave_one_tracer_out": keep,
        "individual_tracers": single,
        "double_DESI_standard_errors": summary(cmb, total / 4),
        "other_surveys_common_CMB": alternative,
        "DES_outside_published_grid": {k: v[2] for k, v in de.items()},
        "SDSS_official": bundles,
        "screen_conditioning": {
            str(w): conditioned(cmb, preds, y, cov, groups, by, w)
            for w in (0.025, 0.05, 0.1, 0.2)
        },
    }
    return rounded(root), np.asarray(ordinates, dtype="<f4").tobytes()


if __name__ == "__main__":
    from acquire_surveys import retain

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    root, ords = run()
    path = HERE / "sky.json"
    if a.write and not path.exists():
        path.write_text(json.dumps(root, indent=2) + "\n")
    if json.loads(path.read_bytes()) != root:
        raise ValueError("Astronomical reductions differ")
    retain(HERE / "tables/likelihoods.f32.gz", ords, a.write, True)
    print(
        "Verified original distance reductions, posterior replacements, held tracers and scale profiles."
    )
