"""Magnitude-only comparison of the first six-link loop readings."""
from collections import Counter
from functools import lru_cache
import json

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import i0e, i1e, roots_laguerre

from . import ruler
from .law import HERE, BOOKINGS

VAR = 3.


def relative(radius, amplitude):
    """Rice log density relative to zero, valid for either sign of the dot."""
    a = np.abs(amplitude)
    z = radius*a/VAR
    return -a*a/(2*VAR) + np.log(i0e(z)) + z


def fit_constant(radius):
    """Maximize over physically allowed common amplitudes, including endpoints."""
    def slope(a):
        if a == 0:
            return np.sum(radius**2/(2*VAR)-1)
        z = radius*a/VAR
        return np.sum((radius/a)*i1e(z)/i0e(z)-1)
    if slope(0.) <= 0:
        return 0.
    if slope(2.) >= 0:
        return 2.
    return float(brentq(slope, 0., 2., xtol=5e-14))


@lru_cache(maxsize=4)
def quadrature(order):
    u, w = roots_laguerre(order)
    return np.sqrt(2*VAR*u), w


def information(amplitude, order=96):
    r, w = quadrature(order)
    a = np.asarray(amplitude)[..., None]
    z = a*r/VAR
    score = (r*i1e(z)/i0e(z)-a)/VAR
    return np.sum(w*np.exp(relative(r, a))*score**2, axis=-1)


def scale(order=96):
    """Scan the compact interval and refine every sampled maximum."""
    def objective(t):
        return 4*(1-t*t)*information(2*t, order)
    grid = np.linspace(0, 1, 1025)
    values = objective(grid)
    peaks = np.flatnonzero((values[1:-1] >= values[:-2]) & (values[1:-1] >= values[2:]))+1
    candidates = [minimize_scalar(lambda u: -objective(u), method="bounded",
                                  bounds=(grid[k-1], grid[k+1]),
                                  options={"xatol": 1e-13}) for k in peaks]
    winner = min(candidates, key=lambda row: row.fun)
    if not winner.success:
        raise ArithmeticError("unresolved maximum")
    return dict(order=order, grid_peaks=len(peaks), t=float(winner.x),
                C=float(-winner.fun), length=float(np.sqrt(-winner.fun)))


def trial(key):
    data = ruler.sample(key)
    # The full sample supplies other columns. Never use the phase-corrected y.
    x, n, raw = data["x"], data["n"], data["raw"]
    scalar = x[:, 0]*n[:, 0]
    spatial = np.sum(x[:, 1:]*n[:, 1:], axis=1)
    t = np.sum(x*n, axis=1)
    if np.any(np.abs(t) > 1+1e-12):
        raise ValueError("nonunit comparison")
    return dict(radius=np.abs(raw), t=t, scalar=scalar, spatial=spatial,
                misplaced=(x*np.roll(n, 1, axis=0)).sum(axis=1),
                path=data["path"])


def score(rows, calibration):
    def collect(field):
        return np.concatenate([row[field] for row in rows])
    r, t = collect("radius"), collect("t")
    fitted = fit_constant(r)
    full = relative(r, 2*t)
    controls = dict(zero=0., frozen=calibration, refitted=fitted,
                    scalar_only=2*collect("scalar"), vector_only=2*collect("spatial"),
                    shifted=2*collect("misplaced"), antipodal=-2*t)
    factor = 4*(1-t*t)*information(2*t)
    return dict(n=len(t), fitted_amplitude=fitted,
                path_counts=dict(sorted(Counter(collect("path").tolist()).items())),
                min_abs_dot=float(np.min(abs(t))), max_factor=float(factor.max()),
                mean_factor=float(factor.mean()),
                log_advantage={k:float(np.sum(full-relative(r, a))) for k,a in controls.items()})


def run():
    archive = json.loads((HERE/"manifest.json").read_text())
    rows = {f"L{l}-{s}": trial(f"L{l}-{s}") for l,s in BOOKINGS}
    first = [k for k in rows if k.startswith("L1-")]
    second = [k for k in rows if k.startswith("L2-")]
    longest = max(second, key=lambda key: archive[key]["writes"])
    a = fit_constant(np.concatenate([rows[k]["radius"] for k in first]))
    def group(keys):
        return score([rows[k] for k in keys], a)
    return dict(quadratures=[scale(m) for m in (48, 96, 192)],
                frozen_amplitude=a, L1=group(first), L2=group(second), longest=longest,
                shorter=group([k for k in second if k != longest]),
                trials={k:dict(sha=archive[k]["receipts"][0]["active_sha256"],
                               **group([k])) for k in rows})


if __name__ == "__main__":
    report = run()
    (HERE/"blind.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    for key in ("quadratures", "L1", "L2", "shorter"):
        print(key, report[key])
