"""Test the signs in Planck Plik-lite TE after fitting one gain on TT and EE."""

from hashlib import sha256
from pathlib import Path
import json

import numpy as np
from scipy.linalg import cho_factor, cho_solve

from posteriors import HERE, ROOT, targets

ARCHIVE = HERE.parent / "cold_acoustic_polarization/plik_lite.npz"
PREDICTIONS = Path(__file__).resolve().parent / "late-sky-comparison.json"
LABELS = ("lcdm_control", "conditional_oph_tilt")
WINDOWS = ((120, 170), (270, 330), (400, 480), (730, 810), (1000, 1100))


def checked(path, pin):
    if sha256(path.read_bytes()).hexdigest() != pin:
        raise ValueError(f"Wrong public spectrum or prediction: {path.name}")


def data():
    checked(ARCHIVE, "ce3a78053a72a8cd544077d8ad99a9e3e10aa441086dec40843f292744251a73")
    checked(PREDICTIONS, "2b57d1f2bb52a4763df342353b5ec2a647cf0db9d05363eb5c3c2dcc271b54d7")
    models = json.loads(PREDICTIONS.read_text())
    with np.load(ARCHIVE, allow_pickle=False) as raw:
        lo, hi = 30 + raw["bin_start"], 30 + raw["bin_end"]
        keep = np.flatnonzero((lo >= 100) & (hi <= 1500))
        if len(keep) != 155 or keep.max() >= 199 or hi[keep].max() != 1494:
            raise ValueError("Changed common Planck window")
        # Stored in the order TT (215), TE (199), EE (199). Reorder to put both auto-powers first.
        order = np.r_[keep, 414 + keep, 215 + keep]
        lower = np.zeros((613, 613))
        lower[np.tril_indices(613)] = raw["lower_triangle"]
        full = lower + np.tril(lower, -1).T
        factor = raw["observation"][order, 0]
        ell = factor[:len(keep)]
        factor = factor * (factor + 1) / (2 * np.pi)
        y = raw["observation"][order, 1] * factor
        cov = full[np.ix_(order, order)] * np.outer(factor, factor)
        blocks = [models["plot_bins"][name] for name in ("TT", "EE", "TE")]
        np.testing.assert_allclose(y, np.hstack([b["observed_D_ell_uK2"] for b in blocks]))
        np.testing.assert_allclose(np.sqrt(cov.diagonal()), np.hstack([b["marginal_sigma_D_ell_uK2"] for b in blocks]))
        # Undo the temperature-only gain in the archived plotting vectors.
        templates = {key: np.hstack([b[key] for b in blocks]) / models["comparisons"][key]["tt_gain_fit"]["gain"]
                     for key in LABELS}
        np.testing.assert_allclose(models["comparisons"][LABELS[1]]["ns"], targets()["ns_C"], atol=1e-15, rtol=0)
    return ell, lo[keep], hi[keep], y, cov, templates, models


def size(c, residual):
    return residual @ cho_solve(cho_factor(c), residual)


def fit(c, y, t):
    weight = cho_solve(cho_factor(c), t)
    variance = 1 / (t @ weight)
    gain = variance * (y @ weight)
    return gain, variance, size(c, y - gain * t)


def predict(c, y, template, n):
    a, b = slice(None, 2*n), slice(2*n, None)
    gain, variance, auto = fit(c[a, a], y[a], template[a])
    link = cho_solve(cho_factor(c[a, a]), c[a, b]).T
    schur = c[b, b] - link @ c[a, b]
    projected, tests = {}, {}
    for tag, factor in (("as_published", 1), ("no_cross", 0), ("reversed", -1)):
        trial = template.copy()
        trial[b] *= factor
        response = trial[b] - link @ trial[a]
        pred = link @ y[a] + gain * response
        pred_cov = schur + variance * np.outer(response, response)
        score = size(pred_cov, y[b] - pred)
        # Independent full-covariance profile identity. TE is excluded from the gain in pred.
        _, _, joint = fit(c, y, trial)
        np.testing.assert_allclose(score, joint - auto, rtol=2e-11, atol=1e-9)
        tests[tag] = score
        projected[tag] = (pred, pred_cov)
    return dict(fixed_joint=size(c, y-template), gain=gain, gain_sd=np.sqrt(variance),
                fitted_TT_EE=auto, conditional_TE=tests), projected["as_published"]


def analyse():
    ell, low, high, y, c, templates, meta = data()
    n = len(ell)
    answer, predictions = {}, {}
    for key, template in templates.items():
        score, predictions[key] = predict(c, y, template, n)
        spec = meta["comparisons"][key]
        np.testing.assert_allclose(score["fixed_joint"], spec["fixed"]["joint"], rtol=1e-11)
        answer[key] = dict(ns=spec["ns"], **score)
    windows = []
    for left, right in WINDOWS:
        sel = (low >= left) & (high <= right)
        wt = sel / c[-n:, -n:].diagonal()
        wt /= wt.sum()
        obs = wt @ y[-n:]
        err = np.sqrt(wt @ c[-n:, -n:] @ wt)
        np.testing.assert_allclose(obs, meta["observed_polarization_windows"]["TE"][f"{left}-{right}"])
        entry = dict(window=[left, right], actual_edges=[int(min(low[sel])), int(max(high[sel]))],
                     bins=int(sel.sum()), observed=obs, marginal_sigma=err)
        for key, (pred, cov) in predictions.items():
            entry[key] = dict(conditional_mean=wt @ pred, conditional_sigma=np.sqrt(wt @ cov @ wt))
        windows.append(entry)
    separation = np.sqrt(size(c, templates[LABELS[1]] - templates[LABELS[0]]))
    return dict(archive=meta["original_archive"], bins_per_channel=n, bounds=[int(low.min()), int(high.max())],
                fixed_background=meta["fixed_background_both"], As=meta["starting_As_both"], camb=meta["camb"],
                fixed_template_distance=separation, scores=answer, TE_windows_in_microkelvin_squared=windows)
