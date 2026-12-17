"""Resolve the first two angular degrees of two free scalar comparisons.

The apparatus labels one monopole and three dipole components. The comparison
tests their clock evolution, using the angular dictionary only for the readout.
"""

import json
from math import log1p, sqrt

import numpy as np

from . import history_filter as hf

SELECT = [0, -3, -2, -1]
STOPS = [0, 1, 2, 4, 8, 16, 32]


def wick(m):
    """Ordered comparison of X0^2/sqrt(2), X0 Xi and X0^4/sqrt(24), Wick ordered."""
    a = m[0, 0]
    out = np.zeros((5, 5), complex)
    out[0, 0] = a**2
    out[0, 1:4] = sqrt(2) * a * m[0, 1:]
    out[1:4, 0] = sqrt(2) * a * m[1:, 0]
    out[1:4, 1:4] = a * m[1:, 1:] + np.outer(m[1:, 0], m[0, 1:])
    out[4, 4] = a**4
    return out


def project(c, filters, lag):
    n = np.arange(filters.shape[1])
    indices = lag + n[:, None] - n
    raw = c[abs(indices)]
    return filters @ np.where(indices >= 0, raw, raw.conj()) @ filters.T


def norm(m):
    return float(np.linalg.norm(m, ord=2))


def ideal(theta, lag):
    return np.diag(np.exp(-1j * lag * theta * np.array([1, 3, 3, 3])))


def read(s, rates, chart, t, responses):
    c = hf.history.ordered(rates)
    identified, _, _ = hf.local_clock.identify(c)
    if len(identified) != len(t):
        raise ValueError("Unresolved lines")
    # With the signed chart gain, C_s(lag) has weights 3 b_sj^2 / sin(theta_j).
    settings = np.eye(len(t))[SELECT] * np.sqrt(np.sin(t) / 3)
    filters = np.array(
        [
            hf.history.pullback(t, responses[s], row, chart["filter_length"])[0]
            for row in settings
        ]
    )
    l1 = float(abs(filters).sum(axis=1).max())
    vis = np.linalg.norm(2 * np.array(rates) - 1, axis=1).min()
    err = 2 * sqrt(2) * hf.ALLOW
    if 2 * err >= vis:
        raise ValueError("Visibility unresolved")
    # Four by four matrix, each entry error bounded by the l1 transfer.
    delta = -16 * hf.history.SCALE * log1p(-err / (vis - err)) * l1**2
    m = np.stack([project(c, filters, j) for j in STOPS])
    return m, {
        "team": chart["endpoints"][s],
        "lines_per_write": identified[SELECT].tolist(),
        "max_chart_discrepancy_selected": float(
            abs(identified[SELECT] - t[SELECT]).max()
        ),
        "max_filter_l1": l1,
        "surface_allowance": delta,
        "bulk_allowance": float((1 + delta) ** 4 - 1),
        "observed_surface_error": [
            norm(x - ideal(t[0], j)) for j, x in zip(STOPS, m, strict=True)
        ],
        "observed_bulk_error": [
            norm(wick(x) - wick(ideal(t[0], j))) for j, x in zip(STOPS, m, strict=True)
        ],
    }


def make():
    meta, chart, data = hf.setup()
    t, responses = hf.calibration(chart)
    if not 0 < t[0] < t[-3] < t[-1] < 3 * t[0] < np.pi:
        raise ValueError("Wrong frequency ordering for the minimax bound")
    i, j, *_ = chart["seams"]
    a, left = read(i, data[str(i)], chart, t, responses)
    b, right = read(j, data[str(j)], chart, t, responses)
    # The last bulk coordinate has the same angular value on the equator
    # for both latitudes if omitted. At opposite poles its sign reverses.
    opposite = wick(a[0])
    upper, lower = np.array([1.0, 0, 0, 0, sqrt(2)]), np.array([1.0, 0, 0, 0, -sqrt(2)])
    split = abs(upper @ opposite @ (upper - lower)) / 3
    d = 3 * t[0] - t[-3]
    return {
        "scope": "Level 1 registered chart. Two calculated follow-ups on a held Gaussian signal. The gains, selected bearings and Wick probes are supplied. Errors compare two-point matrices, not all ordered products.",
        "release": meta["release"],
        "seed": meta["seed"],
        "archive_sha256": meta["archive"],
        "manifest_sha256": meta["mounted_manifest"],
        "probability_sha256": hf.digest(hf.INPUT),
        "per_probability_allowance": hf.ALLOW,
        "stops": STOPS,
        "comparisons": [left, right],
        "max_pair_discrepancy_surface": max(
            norm(x - y) for x, y in zip(a, b, strict=True)
        ),
        "max_pair_discrepancy_bulk": max(
            norm(wick(x) - wick(y)) for x, y in zip(a, b, strict=True)
        ),
        "opposite_pole_contrast_in_self_units": float(split),
        "predicted_error_both": [
            float(max(abs(np.expm1(-1j * k * (t[-3:] - 3 * t[0]))))) for k in STOPS
        ],
        "least_maximum_relative_line_error_free_clock": float(d / (3 * t[0] + t[-3])),
        "max_relative_dipole_error_slow_clock": float(d / (3 * t[0])),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
