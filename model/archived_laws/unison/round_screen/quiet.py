"""The actual pre-pulse filter and the later drive-subtracted reports."""

import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2
from .. import covariance
from . import bands, geometry, receive, series


def quietness(G):
    N = (np.trace(G, axis1=-2, axis2=-1) - 1) / 2
    M = (G[:, 0, 0] - G[:, 1, 1]) / 2 + 1j * G[:, 0, 1]
    overlap = np.linalg.det(G + 0.5 * np.eye(2)) ** (-0.5)
    if np.any(np.linalg.det(G) < 0.25 - 1e-11) or np.any(overlap > 1 + 1e-12):
        raise ValueError("nonphysical conditional covariance")
    return dict(
        occupation=N.tolist(),
        anomalous=np.abs(M).tolist(),
        total=float(N.sum()),
        max_quadrature_error=float(np.max(N + abs(M))),
        vacuum_tv_upper=float(np.sqrt(max(0, 1 - np.prod(overlap)))),
    )


def panel(obs, G, noise):
    values, U = np.linalg.eigh(G + noise)
    y = np.einsum("kji,kj->ki", U, obs).ravel()
    var = values.ravel()

    def statistic(extra):
        return float(np.sum(y * y / (var + extra)))

    def score(extra):
        return 0.5 * (np.sum(np.log1p(extra / var)) + statistic(extra) - statistic(0))

    def limit(tail):
        z = chi2.ppf(tail, len(y))
        if statistic(0) < z:
            return None
        return float(brentq(lambda t: statistic(t) - z, 0, float((y @ y) / z + 1)))

    score0 = statistic(0)
    return dict(
        dimensions=len(y),
        chi2=score0,
        upper_tail=float(chi2.sf(score0, len(y))),
        extra_one_sided_95=limit(0.05),
        extra_one_log_ratio=float(score(1)),
        extra_four_log_ratio=float(score(4)),
        axes=obs.tolist(),
    )


def read(log, tape, receipt):
    surface = geometry.chart(log["faces"])
    k, y, p, z, d, launch = bands.project(log, tape, surface, bands.modes(surface))
    starts = np.array([32, 64, series.OFFSET])
    h, s = bands.H, bands.S
    x, v, a, b, c = covariance._prefix(k, y, p, z, d, starts, h, s)
    width = 99
    if len(p) < starts[-1] + width:
        raise ValueError("missing marks")
    W, noise, w, error = covariance._instrument(k, h, s, width)
    G = np.stack([a * w, c, c, b / w], axis=-1).reshape(len(starts), len(k), 2, 2)
    res = covariance._residual(k, y, p, z, d, starts[-1:], h, x[-1:], v[-1:], 1, width)[
        0
    ]
    measured = np.einsum("kij,kj->ki", W, res)
    out = dict(
        receipts=receipt,
        age=starts.tolist(),
        quiet=[quietness(g) for g in G],
        position_prediction=x[-1].tolist(),
        momentum_prediction=v[-1].tolist(),
        width=int(width),
        inverse_error=float(error),
    )
    out["check"] = [
        panel(measured[:n], G[-1, :n], noise[:n]) for n in [1, 4, 9, 16, 25]
    ]
    return out


def run():
    return read(*receive.both("series"))


if __name__ == "__main__":
    r = run()
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(r, indent=2, allow_nan=False) + "\n"
    )
    for d in r["check"]:
        print({k: v for k, v in d.items() if k != "axes"})
