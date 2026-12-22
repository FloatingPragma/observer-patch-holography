"""Fit level 202 directly to angular and radial BAO, then test the clock interpretation."""

import argparse
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.linalg import solve_triangular
from scipy.optimize import brentq, least_squares
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
RER = HERE.parents[6]
sys.path.insert(0, str(RER / "code/capacity_readback"))
import level202_chronometer_windows as ages  # noqa: E402
import level202_chronometers as chronos  # noqa: E402

BAO = RER / "code/cosmology/paid_trail_bao"
MEAN = BAO / "desi_gaussian_bao_ALL_GCcomb_mean.txt"
COV = BAO / "desi_gaussian_bao_ALL_GCcomb_cov.txt"
table = np.loadtxt(MEAN, dtype=str, skiprows=1)
Z, Y, KIND = table[:, 0].astype(float), table[:, 1].astype(float), table[:, 2]
C = np.loadtxt(COV)
ALL = tuple(range(len(Z)))
LOW = tuple(np.flatnonzero(Z <= 1))
HIGH = tuple(np.flatnonzero(Z > 1))
grid = json.loads((HERE.parent / "results.json").read_text())["grid"]["grid"]
VAC = float(next(g for g in grid if g["L"] == 202)["H_Lambda_km_s_Mpc"])
C_KMS = 299792.458
DRAG = 147.09
SN_B, SN_SIG = 1.003, math.hypot(0.005, 0.010)
NODES, WEIGHTS = leggauss(48)
DEFAULTS = {"mu": 0.43, "rd": DRAG, "b": 1.0}
BOUNDS = {"mu": (0.01, 3.0), "rd": (90.0, 220.0), "b": (0.65, 1.35)}


def geom_z(s, b):
    return np.expm1(b * np.log1p(s))


def readings(s, mu, rd, b):
    s = np.atleast_1d(np.asarray(s, dtype=float))
    u = geom_z(s, b)
    zq = u[:, None] * ((NODES + 1) / 2)
    scale = C_KMS / (VAC * rd)
    dm = scale * u / 2 * (1 / np.sqrt(1 + mu * (1 + zq) ** 3) @ WEIGHTS)
    dh = scale * b * (1 + s) ** (b - 1) / np.sqrt(1 + mu * (1 + u) ** 3)
    dv = np.cbrt(s * dm * dm * dh)
    return dm, dh, dv


def bao(p):
    dm, dh, dv = readings(Z, **p)
    return np.select(
        [KIND == "DM_over_rs", KIND == "DH_over_rs", KIND == "DV_over_rs"],
        [dm, dh, dv],
        default=np.nan,
    )


@lru_cache(maxsize=None)
def chol(indices):
    return np.linalg.cholesky(C[np.ix_(indices, indices)])


def residual(p, indices, sn):
    v = solve_triangular(chol(indices), (bao(p) - Y)[list(indices)], lower=True)
    if sn == "bounded":
        # DES estimates that selection and population drift could raise the
        # reported exponent by up to 0.010. Profile that possible shift.
        bias = np.clip(SN_B - p["b"], 0, 0.010)
        return np.r_[v, (p["b"] + bias - SN_B) / 0.005]
    return np.r_[v, (p["b"] - SN_B) / SN_SIG] if sn else v


def fit(free, indices=ALL, set_to=None, sn=False):
    fixed = {**DEFAULTS, **(set_to or {})}

    def params(x):
        return {**fixed, **dict(zip(free, x, strict=True))}

    opt = least_squares(
        lambda x: residual(params(x), indices, sn),
        x0=[fixed[j] for j in free],
        bounds=np.array([BOUNDS[j] for j in free]).T,
        xtol=2e-13,
        ftol=2e-13,
        gtol=2e-13,
        x_scale="jac",
    )
    if not opt.success or any(opt.active_mask):
        raise ValueError(opt.message)
    return params(opt.x), float(opt.fun @ opt.fun), opt.jac


def profile(free, name, delta, sn=False):
    best, score, _ = fit(free, sn=sn)

    def difference(value):
        _, score_at, _ = fit(
            tuple(k for k in free if k != name), set_to={name: value}, sn=sn
        )
        return score_at - score - delta

    # Find the nearest crossing to avoid forcing nuisance parameters to extreme values.
    ends = []
    for bound in BOUNDS[name]:
        last = best[name]
        for candidate in np.linspace(best[name], bound, 81)[1:]:
            if difference(candidate) >= 0:
                ends.append(
                    brentq(
                        difference,
                        min(last, candidate),
                        max(last, candidate),
                        xtol=3e-12,
                    )
                )
                break
            last = candidate
        else:
            raise ValueError(f"Profile did not cross for {name}")
    return ends


def age_readings(p):
    # Apply the redshift mapping before evaluating galaxy ages and regressing on the
    # observed redshifts. A stellar chronometer is assumed to track source proper time.
    u = 1 + geom_z(ages.SUB_Z, p["b"])
    t = 2 / (3 * VAC) * np.arcsinh(1 / np.sqrt(p["mu"] * u**3))
    return -1 / ((1 + chronos.Z) * ages.slopes(t))


def summarize(free, sn=False):
    p, score, _ = fit(free, sn=sn)
    prediction = bao(p)
    pred_age = age_readings(p)
    sig = np.hypot(chronos.STAT, chronos.SYST)
    age_chol = np.linalg.cholesky(chronos.CORR * np.outer(sig, sig))
    age_err = solve_triangular(age_chol, pred_age - chronos.H, lower=True)
    bchi = residual(p, ALL, False)
    out = dict(
        parameters=p,
        H0_km_s_Mpc=VAC * math.sqrt(1 + p["mu"]),
        total_chi2=score,
        BAO_chi2=float(bchi @ bchi),
        BAO_readings=prediction.tolist(),
        SN_width_displacement_in_reported_sigma=(p["b"] - SN_B) / SN_SIG,
        galaxy_age_window_predictions_km_s_Mpc=pred_age.tolist(),
        age_chi2_at_BAO_parameters=float(age_err @ age_err),
    )
    for name in (k for k in ("rd", "b") if k in free):
        out[name + "_profile_68"] = profile(free, name, 1.0, sn=sn)
        out[name + "_profile_95"] = profile(free, name, chi2.ppf(0.95, 1), sn=sn)
    return out


def cross_predict(free):
    p, _, jac = fit(free, indices=LOW)
    pred = bao(p)
    # Account for inter-block data correlations and propagate training uncertainty.
    transfer = np.linalg.solve(C[np.ix_(LOW, LOW)], C[np.ix_(LOW, HIGH)]).T
    pred_high = pred[list(HIGH)] + transfer @ (Y[list(LOW)] - pred[list(LOW)])
    c0 = C[np.ix_(HIGH, HIGH)] - transfer @ C[np.ix_(LOW, HIGH)]
    jac_pred = []
    for name in free:
        step = max(abs(p[name]), 1.0) * 1e-5
        slope = (
            bao({**p, name: p[name] + step}) - bao({**p, name: p[name] - step})
        ) / (2 * step)
        jac_pred.append(slope[list(HIGH)] - transfer @ slope[list(LOW)])
    design = np.array(jac_pred).T
    propagated = c0 + design @ np.linalg.solve(jac.T @ jac, design.T)
    diff = pred_high - Y[list(HIGH)]
    return dict(
        training_parameters=p,
        held_readings=pred_high.tolist(),
        max_absolute_train_held_covariance=float(abs(C[np.ix_(LOW, HIGH)]).max()),
        held_chi2_frozen=float(diff @ np.linalg.solve(c0, diff)),
        held_chi2_with_linear_training_uncertainty=float(
            diff @ np.linalg.solve(propagated, diff)
        ),
    )


def independent_geometry_check(p):
    errors = []
    for s in np.unique(Z):
        b, mu, rd = p["b"], p["mu"], p["rd"]
        z = float(geom_z(s, b))
        scale = C_KMS / (rd * VAC)

        def integrated(x):
            return (
                scale
                * quad(
                    lambda t: 1 / math.sqrt(1 + mu * (1 + t) ** 3),
                    0,
                    float(geom_z(x, b)),
                    epsabs=1e-13,
                    epsrel=1e-13,
                )[0]
            )

        dm, dh, _ = readings(s, **p)
        errors.append(
            [
                abs(dm[0] - integrated(s)),
                abs(dh[0] - (integrated(s + 1e-5) - integrated(s - 1e-5)) / (2e-5)),
            ]
        )
        assert z > 0
    err = np.max(errors, axis=0)
    assert err[0] < 2e-12 and err[1] < 2e-8
    return err.tolist()


def clock_identity(p):
    # Test the instantaneous identity against a numerical source-age derivative.
    # The empirical age readings themselves use the finite windows in age_readings.
    s = np.unique(Z)
    geom = geom_z(s, p["b"])
    duration_ratio = (1 + geom) / (1 + s)
    dh = readings(s, **p)[1] * p["rd"]
    discrepancies = []
    for gamma in (0.91, 1.0, 1.07):

        def recorded_age(z):
            u = 1 + geom_z(z, p["b"])
            return gamma * 2 / (3 * VAC) * np.arcsinh(1 / np.sqrt(p["mu"] * u**3))

        step = 1.0e-5
        slope = (recorded_age(s + step) - recorded_age(s - step)) / (2 * step)
        age_h = -1 / ((1 + s) * slope)
        recovered = age_h * dh / (C_KMS * duration_ratio)
        differences = np.abs(recovered - 1 / gamma)
        assert np.max(differences) < 2e-9
        discrepancies.append(float(np.max(differences)))
    return discrepancies


def equivalent_expansion(p):
    """Express the same radial and transverse BAO geometry with ordinary redshift."""
    b, mu, rd = p["b"], p["mu"], p["rd"]

    def h_effective(s):
        x = 1 + s
        return VAC / b * math.sqrt(x ** (2 - 2 * b) + mu * x ** (2 + b))

    errors = []
    for s in np.unique(Z):
        dm, dh, _ = readings(s, **p)
        apparent_dm = quad(lambda u: C_KMS / (rd * h_effective(u)), 0, s)[0]
        apparent_dh = C_KMS / (rd * h_effective(s))
        errors.append([abs(apparent_dm - dm[0]), abs(apparent_dh - dh[0])])
    maximum = np.max(errors, axis=0)
    assert maximum.max() < 2e-10
    return dict(
        radial_and_transverse_max_absolute_error_DM_DH=maximum.tolist(),
        H0_effective_over_H0_metric=1 / b,
    )


def local_clock_comparison():
    name = HERE.parents[1] / "row27_metric/records.json"
    arms = json.loads(name.read_text())["timing"]
    first, last = arms[0]["tags"], arms[-1]["tags"]
    assert arms[0]["t"] == -1 / 32 and arms[-1]["t"] == 1 / 32
    scales = [
        (last[i]["total_local_ticks"] / last[i]["returns"])
        / (first[i]["total_local_ticks"] / first[i]["returns"])
        for i in (0, 1)
    ]
    box = []
    for a, b in zip(first, last, strict=True):
        lo, hi = a["simultaneous_99"]
        lo2, hi2 = b["simultaneous_99"]
        box.append([lo2 / hi, hi2 / lo])
    bounds = [box[0][0] / box[1][1], box[0][1] / box[1][0]]
    exact = (last[0]["exact"] / first[0]["exact"]) / (
        last[1]["exact"] / first[1]["exact"]
    )
    assert bounds[0] < exact < bounds[1] < 1
    return dict(
        raw_sha256=hashlib.sha256(name.read_bytes()).hexdigest(),
        two_return_scales=scales,
        ratio_of_scales=scales[0] / scales[1],
        simultaneous_99=bounds,
        finite_expected=exact,
    )


def run():
    assert len(LOW) == 7 and len(HIGH) == 6
    fixed = summarize(("mu",))
    drag = summarize(("mu", "rd"))
    remap = summarize(("mu", "b"))
    remap_sn = summarize(("mu", "b"), sn=True)
    bound_fit, bound_score, _ = fit(("mu", "b"), sn="bounded")
    sn_only, sn_chi, _ = fit(("mu",), set_to={"b": SN_B})
    s = Z[0]
    base = readings(s, **fixed["parameters"])[2][0]
    shifted = [
        float(readings(s + d, **fixed["parameters"])[2][0] - base)
        for d in (-0.0002, 0.0002)
    ]
    redshifts = np.unique(Z)
    b = remap["parameters"]["b"]
    measured = geom_z(redshifts, b)
    # Any s->u relabelling giving an angular distance also fixes its radial
    # derivative. The DESI volume readout uses reported s, not hidden u.
    checks = [
        independent_geometry_check(row["parameters"])
        for row in (fixed, drag, remap, remap_sn)
    ]
    old = json.loads((HERE.parent / "results.json").read_text())
    np.testing.assert_allclose(
        age_readings(fixed["parameters"]),
        ages.reported_rates(VAC, VAC**2 * fixed["parameters"]["mu"]),
        rtol=1e-13,
    )
    earlier = next(r for r in old["BAO_DR2_full"] if r["level"] == 202)
    np.testing.assert_allclose(fixed["BAO_chi2"], earlier["chi2"], rtol=2e-10)
    return dict(
        source_sha256={
            f.name: hashlib.sha256(f.read_bytes()).hexdigest()
            for f in (MEAN, COV, Path(ages.__file__), Path(chronos.__file__))
        },
        H_Lambda_level202=VAC,
        nominal_drag_Mpc=DRAG,
        DES_supernova_width=dict(exponent=SN_B, statistical=0.005, systematic=0.010),
        fixed_readout=fixed,
        free_drag=drag,
        spectral_remap=remap,
        remap_constrained_by_supernova_width=remap_sn,
        comparing_clock_experiments=dict(
            ratio_at_s1_BAO_best=2 ** (b - 1),
            ratio_at_s1_joint_best=2 ** (remap_sn["parameters"]["b"] - 1),
            joint_minus_separate_min_chi2=remap_sn["total_chi2"] - remap["total_chi2"],
            bounded_population_bias=dict(
                parameters=bound_fit,
                joint_chi2=bound_score,
                joint_minus_separate_min_chi2=bound_score - remap["total_chi2"],
            ),
            age_radial_width_identity_max_errors=clock_identity(remap["parameters"]),
            equivalent_standard_redshift_expansion=equivalent_expansion(
                remap["parameters"]
            ),
            native_two_tag_comparison=local_clock_comparison(),
        ),
        supernova_central_prediction=dict(parameters=sn_only, BAO_chi2=sn_chi),
        known_frame_offset=dict(
            sample="BGS",
            observed_bin=s,
            assumed_absolute_shift=0.0002,
            required_mapping_shift_in_units_of_frame_offset=abs(measured[0] - s)
            / 0.0002,
            predicted_DV_over_rd_changes=shifted,
            maximum_fraction_of_distance=max(map(abs, shifted)) / base,
            maximum_fraction_of_reported_distance_error=max(map(abs, shifted))
            / math.sqrt(C[0, 0]),
        ),
        required_spectral_map=dict(
            z_spectral=redshifts.tolist(),
            z_geometric=measured.tolist(),
            geometric_minus_spectral=(measured - redshifts).tolist(),
            log_spectral_period_over_geometric_period=np.log(
                (1 + redshifts) / (1 + measured)
            ).tolist(),
        ),
        low_to_high={
            label: cross_predict(free)
            for label, free in (
                ("identity", ("mu",)),
                ("drag", ("mu", "rd")),
                ("spectral", ("mu", "b")),
            )
        },
        integration_and_radial_derivative_max_errors=checks,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opt = parser.parse_args()
    output = json.loads(
        json.dumps(run()), parse_float=lambda x: float(f"{float(x):.10g}")
    )
    dest = HERE / "readouts.json"
    if opt.write:
        dest.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    elif output != json.loads(dest.read_text()):
        raise ValueError("Readout comparison changed")
    print(
        "Verified the BAO distances, two clock comparisons, known frame offset and held redshift predictions."
    )
