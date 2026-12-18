"""Estimate opening quadratures from completed Unison records without a thermal prior."""

import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2

from .. import observer, reader

V = 1.5
HOT = 1 / (np.sqrt(2) - 1) + 0.5
H = 1 / 3


def information(k, y, z, p, d, s):
    """Information M'R^-1 M and linear statistic M'R^-1 (reports - drive).

    Whiten noise with deterministic opening. The last two columns propagate
    sensitivities of the conditional prediction to the two unknown coordinates.
    """
    n = len(k)
    root = np.sqrt(k)
    info = np.zeros((n, 2, 2))
    rhs = np.zeros((n, 2))
    state = np.zeros((n, 2, 3))
    state[:, :, 1:] = np.eye(2)
    cov = np.zeros_like(info)

    def observe(i, scale, value, noise, recoil):
        j = 1 - i
        var = noise + scale**2 * cov[:, i, i]
        res = value - scale * state[:, i, 0]
        a = state[:, i, 1:] * scale[:, None]
        info[:] += a[:, :, None] * a[:, None, :] / var[:, None, None]
        rhs[:] += a * (res / var)[:, None]
        gain = (cov[:, :, i] * scale[:, None]).copy()
        state[:, :, 0] += gain * (res / var)[:, None]
        state[:, :, 1:] -= gain[:, :, None] * a[:, None, :] / var[:, None, None]
        cov[:] -= gain[:, :, None] * gain[:, None, :] / var[:, None, None]
        cov[:, j, j] += recoil

    def move(i, shear):
        j = 1 - i
        state[:, i] += shear[:, None] * state[:, j]
        cov[:, i, :] += shear[:, None] * cov[:, j, :]
        cov[:, :, i] += shear[:, None] * cov[:, :, j]

    for t in range(len(p)):
        observe(0, root, np.r_[0, y[t]], 1 / s, s * k / 4)
        move(1, -H * k / 2)
        state[1:, 1, 0] += d[t]
        observe(1, np.ones(n), p[t], 1 / (2 * s), s / 2)
        move(0, np.full(n, H))
        observe(0, root, np.r_[0, z[t]], 1 / s, s * k / 4)
        move(1, -H * k / 2)
    return info, rhs


def sufficient(info, rhs):
    if not np.any(info):
        return np.array([]), np.array([])
    eig, frame = np.linalg.eigh(info)
    if eig[0, 0] != 0 or eig[0, 1] <= 0 or np.any(eig[1:] <= 0):
        raise ValueError("unexpected invisible component")
    noise = 1 / eig.ravel()[1:]
    estimate = (rhs[:, None, :] @ frame).ravel()[1:] * noise
    return noise, estimate


def summarize(noise, estimate):
    n = len(estimate)
    if not n:
        return dict(directions=0, status="no active pass")

    def pivot(v):
        return float(np.sum(estimate**2 / (noise + v)))

    def inverse(q):
        if pivot(0) < q:
            return None
        return float(brentq(lambda v: pivot(v) - q, 0, 1 + estimate @ estimate / q))

    low, high = chi2.ppf([0.025, 0.975], n)
    upper = inverse(low)
    lower = inverse(high)
    ratio = (V + noise) / (HOT + noise)
    return dict(
        directions=n,
        interval95=None if upper is None else [lower or 0.0, upper],
        quiet_start_chi2=pivot(0.5),
        nominal_chi2=pivot(V),
        hotter_chi2=pivot(HOT),
        central95=[float(low), float(high)],
        log_nominal_over_hotter=float(
            (pivot(HOT) - pivot(V) - np.log(ratio).sum()) / 2
        ),
        expected_log_nominal_over_hotter=float((ratio - 1 - np.log(ratio)).sum() / 2),
    )


def run():
    rows, parts = [], []
    for address in (0, 1, 2, 3, "repeat", "prospective"):
        log, tape, _, receipt = observer.receive(address)
        other = observer.receive(address, len(log["faces"]) - 1)[-1]
        if other["active_sha256"] != receipt["active_sha256"]:
            raise ValueError("active records differ")
        inp = reader.basis_inputs(log, tape, reader.verify(log, tape)[0])
        pair = sufficient(
            *information(*(inp[key] for key in ("k", "y", "z", "p", "d", "s")))
        )
        parts.append(pair)
        rows.append(dict(address=address, receipt=receipt, **summarize(*pair)))
    return dict(
        nominal=V,
        hotter=float(HOT),
        rows=rows,
        pooled=summarize(*(np.concatenate(group) for group in zip(*parts))),
    )


if __name__ == "__main__":
    data = run()
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )
    for r in data["rows"] + [data["pooled"]]:
        print(
            r.get("address", "pooled"),
            r["directions"],
            r.get("interval95"),
            r.get("log_nominal_over_hotter"),
        )
