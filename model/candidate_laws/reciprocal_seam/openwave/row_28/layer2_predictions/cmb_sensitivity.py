#!/usr/bin/env python3
"""Audit whether already published borrowed-transfer CMB templates are distinguishable.

For two fixed templates mu_A and mu_B with common Gaussian covariance C,
any linear contrast w has separation |w.T (mu_B - mu_A)| / sqrt(w.T C w)
at most d = sqrt((mu_B - mu_A).T C^-1 (mu_B - mu_A)). Whitening gives
Cauchy-Schwarz, with equality for w proportional to C^-1 (mu_B - mu_A).
With equal priors for these two fixed Gaussian templates only, minimum error
is Phi(-d/2). This is neither a p-value nor a probability for OPH or LCDM.
These are same-standard-transfer diagnostics, not native sky spectra or
prospective tests. No numerical CAMB rerun or native simulation is required.
"""

from argparse import ArgumentParser
from hashlib import sha256
import json
from math import erfc, sqrt, log1p
from pathlib import Path

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.linalg import cholesky, solve_triangular


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def verify(p, h):
    if digest(p) != h:
        raise ValueError(f"Unexpected hash: {p}")


def ordered_cov(lt, size):
    x = np.zeros((size, size))
    x[np.tril_indices(size)] = lt
    return x + np.tril(x, -1).T


def whiten(cov, a):
    return solve_triangular(cholesky(cov, lower=True), a, lower=True)


def norm2(a):
    return float(a @ a)


def sqnorm(cov, a):
    return norm2(whiten(cov, a))


def eq(a, b):
    if not np.allclose(a, b, rtol=2e-11, atol=2e-11):
        raise ValueError(f"Expected agreement: {a} vs {b}")


def separation(cov, a, b):
    # Cross-check triangular whitening and positive-definite direct solve.
    delta = b - a
    d2 = sqnorm(cov, delta)
    eq(d2, delta @ cho_solve(cho_factor(cov), delta))
    d = sqrt(d2)
    return {"distance_squared": d2, "distance": d,
            "minimum_equal_prior_classification_error_for_fixed_templates": 0.5 * erfc(d / (2 * sqrt(2)))}


def gain_independent(cov, a, b):
    ua, ub = whiten(cov, a), whiten(cov, b)
    ga, gb = (float(ua @ ub / (v @ v)) for v in (ua, ub))
    return {"control_unit_gain_to_nearest_branch_gain": sqrt(norm2(ua-gb*ub)),
            "branch_unit_gain_to_nearest_control_gain": sqrt(norm2(ub-ga*ua))}


def planck(atlas, archive):
    receipt = json.loads(atlas.read_text())
    pin = "ce3a78053a72a8cd544077d8ad99a9e3e10aa441086dec40843f292744251a73"
    verify(archive, pin)
    names = ["lcdm_control", "conditional_oph_tilt"]
    plot = receipt["plot_bins"]
    stored_d, gains = {}, {}
    with np.load(archive, allow_pickle=False) as z:
        lo, hi = 30 + z["bin_start"], 30 + z["bin_end"]
        idx = np.where((lo >= 100) & (hi <= 1500))[0]
        n = len(idx)
        used = np.concatenate([idx, idx + 215, idx + 414])
        cov = ordered_cov(z["lower_triangle"], 613)[np.ix_(used, used)]
        y = z["observation"][used, 1]
        ell = z["observation"][idx, 0]
    for channel in ("TT", "TE", "EE"):
        eq(ell, plot[channel]["ell"])
    fac = np.tile(ell * (ell+1) / (2 * np.pi), 3)
    eq(y * fac, np.concatenate([plot[t]["observed_D_ell_uK2"] for t in ("TT","TE","EE")]))
    eq(np.sqrt(np.diag(cov))*fac,
       np.concatenate([plot[t]["marginal_sigma_D_ell_uK2"] for t in ("TT","TE","EE")]))
    for name in names:
        source = np.concatenate([plot[t][name] for t in ("TT", "TE", "EE")]) / fac
        spec = receipt["comparisons"][name]
        stored_d[name] = source / spec["tt_gain_fit"]["gain"]
        eq(sqnorm(cov, y-stored_d[name]), spec["fixed"]["joint"])
    a,b = [stored_d[k] for k in names]
    ctt = cov[:n, :n]
    bt = cho_solve(cho_factor(ctt), cov[:n, n:]).T
    sc = cov[n:, n:] - bt @ cov[:n, n:]
    conditional = lambda v: v[n:] - bt @ v[:n]
    eq(sqnorm(cov, b-a), sqnorm(ctt, (b-a)[:n])+sqnorm(sc, conditional(b-a)))
    for name in names:
        v=stored_d[name]
        wa, wy = whiten(ctt, v[:n]), whiten(ctt, y[:n])
        g = float(wa @ wy / (wa @ wa))
        vg = 1 / norm2(wa)
        pred = g * conditional(v)
        res = conditional(y) - pred
        post = sc + vg * np.outer(conditional(v), conditional(v))
        held = sqnorm(post, res)
        eq(g, receipt["comparisons"][name]["tt_gain_fit"]["gain"])
        eq(held, receipt["comparisons"][name]["tt_gain_fit"]["held_polarization_chi2_with_gain_error"])
        logdet_term = log1p(vg * sqnorm(sc, conditional(v)))
        gains[name] = {"tt_gain": g, "held_polarization_chi2": held,
                       "held_polarization_logdet_penalty": logdet_term,
                       "held_polarization_minus2log_predictive_density_without_common_constants": held+logdet_term}
    return {"input_sha256": {"planck_late_sky_receipt": digest(atlas), "planck_covariance": pin},
            "bins_per_channel": n,
            "fixed_gain_all_channels": separation(cov, a, b),
            "fixed_gain_temperature": separation(ctt, a[:n], b[:n]),
            "fixed_gain_conditional_polarization": separation(sc, conditional(a), conditional(b)),
            "floated_gain_joint_shape_distance_in_covariance_units": gain_independent(cov, a, b),
            "relative_fixed_gain_joint_chi2_branch_minus_control": sqnorm(cov,y-b)-sqnorm(cov,y-a),
            "tt_only_gain_held_polarization": gains,
            "relative_held_polarization_minus2log_density_branch_minus_control":
                gains[names[1]]["held_polarization_minus2log_predictive_density_without_common_constants"]
                - gains[names[0]]["held_polarization_minus2log_predictive_density_without_common_constants"]}


def act(receipt):
    z=json.loads(receipt.read_text())
    yo=z["observations"]
    y=np.asarray(yo["data"])
    cov=ordered_cov(yo["covariance_lower"],len(y))
    a=np.asarray(z["fits"]["free_tilt"]["predicted_bandpowers"])
    b=np.asarray(z["fits"]["fixed_tilt"]["predicted_bandpowers"])
    fit_control=sqnorm(cov,y-a)
    fit_branch=sqnorm(cov,y-b)
    eq(fit_control, z["fits"]["free_tilt"]["chi2"])
    eq(fit_branch, z["fits"]["fixed_tilt"]["chi2"])
    eq(fit_branch-fit_control,z["delta_chi2"])
    stat=separation(cov,a,b)
    stat.pop("minimum_equal_prior_classification_error_for_fixed_templates")
    return {"input_sha256": digest(receipt), "bands":len(y),
            "retrospective_fitted_template_distance":stat,
            "control_chi2":fit_control,"branch_chi2":fit_branch,"relative_chi2":fit_branch-fit_control}


if __name__ == "__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--planck-receipt", type=Path, required=True)
    p.add_argument("--planck-archive", type=Path, required=True)
    p.add_argument("--act-receipt", type=Path, required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    z={"scope":"Retrospective measured bandpower template diagnostics. Both branches use standard transfer, not native physical OPH. Equal-prior classification error, where shown, assumes only the two exactly fixed templates and known common Gaussian noise.",
       "planck_pr3":planck(a.planck_receipt,a.planck_archive),"act_dr6":act(a.act_receipt)}
    a.output.write_text(json.dumps(z,indent=2,allow_nan=False)+"\n")
