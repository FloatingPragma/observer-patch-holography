"""One phase filter on a settled small sphere. Separate the finite and continuum tests."""

import json
from math import log1p, sqrt

import numpy as np
from scipy.linalg import toeplitz
from scipy.special import jv

from ..conformal_path import history, local_clock
from .registration import HERE, MANIFEST, RUNS, digest

FOLDER = HERE.parent / "conformal_path"
INDEX = FOLDER / "history.json"
INPUT = FOLDER / "probabilities.json"
ALLOW = 1e-12
RADIUS = 15
DELAYS = (0, 1, 2, 4, 6)
LONG = (0, 6, 12, 24, 48, 96, 192)


def setup():
    if (
        digest(INDEX)
        != "867e4d9b22380dba6fc0c1982e3886c9dfe3fdc2467eced183b0c61e883c4165"
    ):
        raise ValueError("Wrong chart")
    meta = json.loads(INDEX.read_bytes())
    entry = meta["charts"][0]
    archive = RUNS / "level1-seed2026120113.npz"
    if digest(archive) != entry["archive"] or entry["mounted_manifest"] != MANIFEST[1]:
        raise ValueError("Archive identity")
    with np.load(archive, allow_pickle=False) as z:
        assert (z["primary_rows"][:, 47] == 1).all() and len(z["primary_rows"]) == 80
    if (
        digest(INPUT)
        != "97d32eb753cf7a4390627e046bdbea460f3611789ba0506dd51a7e0e6b5ba81a"
    ):
        raise ValueError("Different phase records")
    return entry, meta["experiment"], json.loads(INPUT.read_bytes())["vacuum"]


def calibration(chart):
    # The two observers share the chart weights, clock and seam orientation.
    i, j = np.array(chart["faces"]).T
    area = np.array(chart["corners"]) / 6
    c = (np.eye(len(area))[i] - np.eye(len(area))[j]) / np.sqrt(area)
    w, v = np.linalg.eigh(c.T @ c)
    return 2 * np.arcsin(np.sqrt(w[1:]) / 6), c @ v[:, 1:]


def response(corr, delay, half):
    """A and B are the local Wick square and fourth, each of unit variance."""
    if len(corr) <= 2 * half or corr[0].real <= 0:
        raise ValueError("Need a positive pilot and every lag")
    y = jv(np.arange(-half, half + 1), delay)
    d = toeplitz(corr[: 2 * half + 1] / corr[0].real)
    d[np.diag_indices(len(d))] = 1
    u = (d**2) @ y
    # Wick order A_i B_j A_k permits two edges ij and two edges jk only.
    return np.array([y @ u, y @ (d**4) @ y, sqrt(6) * y @ abs(u) ** 2]).real


def propagate(rate, weight, pilot):
    vis = np.linalg.norm(2 * np.array(rate) - 1, axis=1).min()
    err = 2 * sqrt(2) * ALLOW
    if 2 * err >= vis:
        raise ValueError("Visibility unresolved")
    # Each three-stop logarithm has sum of absolute multiplicities four.
    delta = -4 * history.SCALE * log1p(-err / (vis - err)) * weight**2
    if delta >= pilot:
        raise ValueError("Pilot unresolved")
    e = 2 * delta / (pilot - delta)
    norm = max(sum(abs(jv(np.arange(-RADIUS, RADIUS + 1), u))) for u in DELAYS)
    # The measured normalized covariances may exceed one by the error e.
    return float(4 * sqrt(6) * norm**3 * e * (1 + e) ** 3)


def spectral_triple(theta, weights, delay):
    """Exact periodic multiplier in the finite spectrum, before tap truncation."""
    p = weights / sum(weights)
    a, b = np.triu_indices(len(theta))
    x = theta[a] + theta[b]
    prob = p[a] * p[b] * (1 + (a != b).astype(int))
    phase = np.sin(x)[:, None] - np.sin(x) + np.sin(x[None, :] - x[:, None])
    return float(sqrt(6) * prob @ np.cos(delay * phase) @ prob)


def forecast(chart, source, target, rates):
    t, modes = calibration(chart)
    u, _ = history.pullback(t, modes[source], modes[target], chart["filter_length"])
    c = history.ordered(rates)
    predicted = history.transfer(c, u, chart["last_prediction"] - 1)
    table = np.array([response(predicted, l, RADIUS) for l in DELAYS])
    theta, weights, _ = local_clock.identify(c)
    if not (np.all(weights > 0) and 0 < min(theta) <= max(theta) < np.pi / 2):
        raise ValueError("Unresolved positive lines")
    # A long series on the source itself. Compare the time and spectral sums.
    long = np.array([response(c, l, 280) for l in LONG])
    reference = np.array([spectral_triple(theta, weights, l) for l in LONG])
    p = weights / sum(weights)
    # Each off-diagonal pair appears in both orders. Any extra resonances
    # from equal sums of different pairs only raise the Cesaro floor.
    floor = sqrt(6) * (2 * sum(p**2) ** 2 - sum(p**4))
    return table, {
        "team": chart["endpoints"][source],
        "predicted_ABA": table[:, 2].round(9).tolist(),
        "transfer_l1": round(float(sum(abs(u))), 6),
        "triple_error_from_probability_allowance": round(
            propagate(rates, sum(abs(u)), predicted[0].real), 6
        ),
        "local_mode_count": len(theta),
        "local_average_lower_from_fitted_lines": round(float(floor), 8),
        "local_ABA": long[:, 2].round(8).tolist(),
        "local_pair_error": float(abs(long[:, :2] - 1).max()),
        "local_spectral_repeat_error": float(abs(reference - long[:, 2]).max()),
    }


def make():
    meta, chart, data = setup()
    i, j, target, blank = chart["seams"]
    guesses = [forecast(chart, s, target, data[str(s)]) for s in (i, j)]
    # Open the third series only after both forecasts.
    held = history.ordered(data[str(target)])
    test = np.array([response(held, l, RADIUS) for l in DELAYS])
    return {
        "scope": "Calculated Wick comparisons on a held transverse Gaussian preparation of the settled Level 1 chart. These are predicted ordered moments, not samples of a sharp field history.",
        "release": meta["release"],
        "seed": meta["seed"],
        "archive_sha256": meta["archive"],
        "manifest_sha256": meta["mounted_manifest"],
        "probability_sha256": digest(INPUT),
        "chart_sha256": digest(INDEX),
        "per_probability_allowance": ALLOW,
        "radius": RADIUS,
        "filter_parameters": DELAYS,
        "own_parameters": LONG,
        "forecasts": [
            {**report, "max_difference": float(abs(answer - test).max())}
            for answer, report in guesses
        ],
        "reserved_team": chart["endpoints"][target],
        "reserved_AA_BB_ABA": test.round(10).tolist(),
        "direct_triple_allowance": propagate(data[str(target)], 1, held[0].real),
        "blank_bridge_max": float(abs(history.ordered(data[str(blank)])).max()),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
