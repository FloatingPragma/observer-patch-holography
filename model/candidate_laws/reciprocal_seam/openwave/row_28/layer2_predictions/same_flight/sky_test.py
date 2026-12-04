"""Compare spectral redshifts with two published supernova clocks."""

import argparse
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
import pickletools
from urllib.request import urlopen

import numpy as np

from ..drift_control import FIT_B


HERE = Path(__file__).resolve().parent
AGES = (HERE.parents[4] / "mamenas_visser/openwave/gravity_geometry/row28_level"
        / "observer_comparisons/spectral-ages.json")
AGES_SHA256 = "7259f8ada45fc850113559ad042db850b2e4cdb788ff01137c0f373c724e0ebb"
DES_REV = "8ebec41f9a4c82dbccd0eaea700ac4ba91e5baca"
DES_BASE = f"https://raw.githubusercontent.com/ryanwhite1/DES-Time-Dilation/{DES_REV}/"
DES_INPUTS = {
    "scaled": ("iBAND_pickled_data", "166287a0a4c59519949751e1f14bb0c0b9256227cfecda02254d2bad2e214a75"),
    "unscaled": ("iBAND_pickled_data_non_deredshifted", "be8f95c197bdf231be3111564470e4057bd069284c3f734a7d808a2d4f093260"),
}
DES_CACHE = HERE / "des-i-widths.npz"
DES_CACHE_SHA256 = "e9ba6a6aad57380d5bd2b22718623d366717462df5f24686513be183a42eba2f"
OUT = HERE / "sky.json"


def published_columns(raw, digest):
    """Extract the two fixed numeric blocks without running the authors' pickle."""
    if sha256(raw).hexdigest() != digest:
        raise ValueError("DES table differs from the pinned release")
    blocks = [arg for op, arg, _ in pickletools.genops(raw) if op.name == "BINBYTES"]
    identifiers, values = blocks
    cids = np.frombuffer(identifiers, dtype="<i8")
    # The release stores z, Width, Width_err, Width_err_floor, Width_err_data.
    z, width, error, _, _ = np.frombuffer(values, dtype="<f8").reshape(5, len(cids))
    return {"cid": cids, "z": z, "width": width, "error": error}


def reacquire():
    with np.load(DES_CACHE, allow_pickle=False) as cache:
        for label, (filename, digest) in DES_INPUTS.items():
            with urlopen(DES_BASE + filename, timeout=30) as response:
                table = published_columns(response.read(), digest)
            for name, column in table.items():
                saved = cache[f"{label}_{name}"]
                if saved.dtype != column.dtype or not np.array_equal(saved, column):
                    raise ValueError("Cached DES measurements differ from their source")


def paired_widths(scaled, unscaled):
    for table in (scaled, unscaled):
        size = len(table["cid"])
        if (len(np.unique(table["cid"])) != size
                or any(np.shape(col) != (size,) for col in table.values())
                or any(not np.isfinite(col).all() for col in table.values())
                or any(np.any(table[key] <= 0) for key in ("width", "error", "z"))):
            raise ValueError("Malformed DES observations")
    cids, first, second = np.intersect1d(scaled["cid"], unscaled["cid"], return_indices=True)
    if not np.array_equal(scaled["z"][first], unscaled["z"][second]):
        raise ValueError("Redshift differs for the same supernova")
    keep = ((scaled["error"][first] < scaled["width"][first])
            & (unscaled["error"][second] < unscaled["width"][second]))
    z = scaled["z"][first[keep]]
    low = z < .5
    log_widths = [np.log(table["width"][idx[keep]]) for table, idx in ((scaled, first), (unscaled, second))]

    def held_contrast(values):
        return float(np.mean(values[~low]) - np.mean(values[low]))

    leverage = held_contrast(np.log1p(z))
    observed = [held_contrast(values) for values in log_widths]
    reference_shift = held_contrast(log_widths[0] - log_widths[1])
    model_separation = (1 - FIT_B) * leverage
    return {
        "scaled_rows": len(scaled["cid"]), "unscaled_rows": len(unscaled["cid"]),
        "common_objects": len(cids), "common_failing_width_error_cut": int(sum(~keep)),
        "low_and_high_counts": [int(sum(low)), int(sum(~low))],
        "redshift_range": [float(min(z)), float(max(z))],
        "high_minus_low_mean_log_one_plus_s": leverage,
        "scaled_and_unscaled_high_minus_low_mean_log_width": observed,
        "scaled_and_unscaled_held_residuals_ordinary": [v-leverage for v in observed],
        "scaled_and_unscaled_held_residuals_remap": [v-FIT_B*leverage for v in observed],
        "paired_reference_contrast_shift": reference_shift,
        "two_fixed_forecasts_separation": model_separation,
        "absolute_shift_over_forecast_separation": abs(reference_shift/model_separation),
    }


def age_forecast(z, rates, errors, exponent):
    """Fit the template rate on nearby spectra, propagate its uncertainty jointly."""
    near = z < .2
    shape = (1 + z) ** (-exponent)
    variance = 1 / np.sum((shape[near] / errors[near])**2)
    gain = variance * np.sum(rates[near] * shape[near] / errors[near]**2)
    mean = gain * shape[~near]
    covariance = np.diag(errors[~near]**2) + variance * np.outer(shape[~near], shape[~near])
    residual = rates[~near] - mean
    chi2 = residual @ np.linalg.solve(covariance, residual)
    return mean, covariance, {"nearby_gain": gain, "gain_sd": sqrt(variance), "held_chi2": chi2,
                              "held_minus_twice_log_density": chi2 + np.linalg.slogdet(covariance)[1]
                              + len(mean)*np.log(2*np.pi)}


def gaussian_kl(mean_p, cov_p, mean_q, cov_q):
    delta = mean_p - mean_q
    return .5 * (np.trace(np.linalg.solve(cov_q, cov_p)) - len(delta)
                 + delta @ np.linalg.solve(cov_q, delta)
                 + np.linalg.slogdet(cov_q)[1] - np.linalg.slogdet(cov_p)[1])


def aging(rows):
    z, rates, errors = np.array([[r[k] for k in ("z", "rate", "sigma")] for r in rows]).T
    laws = {key: age_forecast(z, rates, errors, b) for key, b in
            (("ordinary", 1.), ("remap", FIT_B), ("constant_rate", 0.))}
    a, ca, _ = laws["ordinary"]
    b, cb, _ = laws["remap"]
    kl = [gaussian_kl(a, ca, b, cb), gaussian_kl(b, cb, a, ca)]
    return {
        "nearby_and_distant_spectra_objects": [int(sum(z < .2)), int(sum(z >= .2))],
        "calibrations_and_held_scores": {k: v[2] for k, v in laws.items()},
        "maximum_linear_mean_separation_in_ordinary_sd": sqrt((a-b) @ np.linalg.solve(ca, a-b)),
        "conditional_predictive_KL_in_both_directions_nats": kl,
        "equal_prior_success_ceiling_any_rule": .5*(1+sqrt(min(kl)/2)),
    }


def report():
    age_bytes = AGES.read_bytes()
    if sha256(age_bytes).hexdigest() != AGES_SHA256:
        raise ValueError("Spectral aging table differs from the verified transcription")
    if sha256(DES_CACHE.read_bytes()).hexdigest() != DES_CACHE_SHA256:
        raise ValueError("Cached DES measurements differ from the two verified tables")
    with np.load(DES_CACHE, allow_pickle=False) as cache:
        tables = [{key: cache[f"{label}_{key}"] for key in ("cid", "z", "width", "error")}
                  for label in DES_INPUTS]
    return {"spectral_remap_exponent": FIT_B, "DES_commit": DES_REV,
            "DES_input_sha256": {name: digest for name, digest in DES_INPUTS.values()},
            "DES_cached_columns_sha256": DES_CACHE_SHA256, "age_transcription_sha256": AGES_SHA256,
            "DES_i_band": paired_widths(*tables),
            "spectral_ages": aging(json.loads(age_bytes))}


def rounded_report():
    return json.loads(json.dumps(report(), allow_nan=False), parse_float=lambda v: round(float(v), 10))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--reacquire", action="store_true", help="compare cached rows to both public DES tables")
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if args.reacquire:
        reacquire()
    result = rounded_report()
    if args.verify:
        from ....receipts import matches
        if not matches(OUT, result):
            raise SystemExit("Different held sky-clock readings")
        print("Verified the paired DES widths and the calibrated spectral-aging comparison.")
    else:
        print(json.dumps(result, indent=2))
