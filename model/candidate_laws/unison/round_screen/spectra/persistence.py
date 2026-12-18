"""Finite persistence controls for the response to one opening pulse.

Only time profiles, clocks and receipt metadata enter. See PERSISTENCE.md for
the deterministic damping inequality and the scope of the product prediction.
"""

from itertools import combinations_with_replacement
from math import exp, hypot, log, pi, sin, sqrt

import numpy as np
from scipy.optimize import minimize_scalar

from .controls import _frequency


TOL = 0.05
BAND = 0.02
TAU = 2 * pi


def _window(y):
    """Independent free-phase sinusoid on one window, with no supplied line."""
    t = np.arange(len(y))
    nfft = 1 << (16 * len(y) - 1).bit_length()
    peak = int(np.argmax(np.abs(np.fft.rfft(y, nfft))))
    if peak == 0 or peak == nfft // 2 or np.linalg.norm(y) == 0:
        return None

    def fit(w):
        basis = np.column_stack((np.cos(w*t), np.sin(w*t)))
        ab = np.linalg.lstsq(basis, y, rcond=None)[0]
        return np.linalg.norm(y - basis @ ab), ab

    # A raw Fourier maximum can shift due to the negative-frequency image.
    # Search the *fitted* residual across a full ordinary bin on either side
    # before refining. Padding merely supplies a fine numerical grid.
    step = TAU / nfft
    reach = int(np.ceil(nfft / len(y)))
    candidates = range(max(1, peak-reach), min(nfft//2, peak+reach+1))
    peak = min(candidates, key=lambda j: fit(j*step)[0])
    result = minimize_scalar(
        lambda w: fit(w)[0] ** 2, method="bounded",
        bounds=((peak - 1) * step, (peak + 1) * step), options={"xatol": 1e-13},
    )
    if not result.success:
        return None
    err, ab = fit(result.x)
    return float(result.x), ab, float(err / np.linalg.norm(y))


def _decay(y, theta):
    """Necessary damping ceiling given two measured windows and a frequency band."""
    lo, hi = theta*(1-BAND), theta*(1+BAND)
    q = len(y)//4
    if not 0 < lo < hi < pi or q == 0:
        return None
    u = 1 / min(sin(lo), sin(hi))
    start, end = (float(np.linalg.norm(v)) for v in (y[:q], y[-q:]))
    if q <= u or min(start, end) <= 0:
        return None
    ratio = end/start
    rhs = (1+TOL)/(1-TOL) * sqrt((q+u)/(q-u)) / ratio
    return dict(end_start_norm=ratio, gamma_max=log(rhs)/(len(y)-2*q+1))


def _channel(raw, train, pin):
    launch = _frequency(raw, train, pin)
    if launch is None:
        return dict(flags=["unresolved launch"])
    theta = launch["theta"]
    y = raw[train:]
    half = len(y)//2
    out = dict(theta=theta, cycles=(len(y)-1)*theta/TAU,
               held_error=launch["held_error"], flags=[])
    flags = out["flags"]
    if launch["amplitude"] <= 0 or max(launch["training_error"], launch["held_error"]) > TOL:
        flags.append("launch forecast")
    if half < 16 or (half-1)*theta < 2*TAU:
        flags.append("short")
        return out
    # Check that the undamped launch prediction itself fits the two windows
    # of the inequality. Otherwise rejecting a damping rate could be vacuous.
    age = np.arange(train + 1, len(raw) + 1) - (0 if pin else 0.5)
    fixed = launch["amplitude"] * (np.sin if pin else np.cos)(theta * age)
    q = len(y)//4
    ends = (slice(0, q), slice(-q, None))
    if any(np.linalg.norm(y[s]) == 0 for s in ends):
        flags.append("silent quarter")
        return out
    out["end_error"] = float(max(np.linalg.norm((fixed-y)[s])/np.linalg.norm(y[s])
                                 for s in ends))
    if out["end_error"] > TOL:
        flags.append("endpoint forecast")
    first, last = _window(y[:half]), _window(y[half:])
    if first is None or last is None:
        flags.append("unresolved window")
        return out
    w1, ab, e1 = first
    w2, cd, e2 = last
    t = np.arange(half, len(y))
    prediction = ab[0]*np.cos(t*w1) + ab[1]*np.sin(t*w1)
    error = float(np.linalg.norm(y[half:] - prediction) / np.linalg.norm(y[half:]))
    ratio = hypot(*cd) / hypot(*ab)
    if max(e1, e2, error, abs(ratio - 1)) > TOL:
        flags.append("envelope or waveform")
    if max(abs(w/theta - 1) for w in (w1, w2)) > BAND:
        flags.append("frequency")
    decay = _decay(y, theta)
    if decay is None or decay["gamma_max"] <= 0:
        flags.append("no damping bound")
    out.update(early=w1, late=w2, amplitude_ratio=ratio, forecast_error=error,
               window_error=max(e1, e2), decay=decay)
    return out


def _products(modes, degree):
    """Conditional sums and products, each distinct constituent tuple once."""
    rows = []
    possible = 0
    for order in (2, 4):
        for js in combinations_with_replacement(range(5), order):
            if sum(js) + order//2 - 1 != degree:
                continue
            possible += 1
            if not all(modes[j]["passed"] for j in js):
                continue
            pair = []
            for d in ("rate", "close"):
                inputs = [modes[j][d] for j in js]
                early, late = (sum(x[k] for x in inputs) for k in ("early", "late"))
                if max(early, late) >= pi:
                    break
                gamma = sum(x["decay"]["gamma_max"] for x in inputs)
                pair.append(dict(
                    drift=abs(late/early-1),
                    gain_change=abs(exp(sum(log(x["amplitude_ratio"]) for x in inputs))-1),
                    cycles=sum(x["cycles"] for x in inputs),
                    tau_writes_min=1/gamma,
                ))
            if len(pair) == 2:
                rows.extend(pair)
    out = dict(degree=degree, tested=len(rows)//2, possible=possible)
    if rows:
        out.update(_summarize(rows))
    return out


def _summarize(rows):
    return dict(min_cycles=min(r["cycles"] for r in rows),
                max_fractional_drift=max(r["drift"] for r in rows),
                max_gain_change=max(r["gain_change"] for r in rows),
                tau_writes_min=min(r["tau_writes_min"] for r in rows))


def _trial(row):
    n, train = row["passes"], row["train"]
    digest = row["receipts"]["first"]["active_sha256"]
    if not digest or digest != row["receipts"]["last"]["active_sha256"]:
        raise ValueError("different active histories")
    y = np.asarray([row["reports"][k] for k in ("rate", "close")], dtype=float)
    if y.shape != (2, 5, n) or not np.isfinite(y).all():
        raise ValueError("invalid detector profiles")
    result = dict(level=row["level"], seed=row["seed"], active_sha256=digest,
                  train=train, held=n-train, profiles=[], conditional=[])
    if train < 12 or n-train < 8:
        return dict(result, reason="short record")
    half = (n-train)//2
    result["rayleigh_rad"] = TAU/half
    for ell in range(5):
        rate, close = (_channel(y[j, ell], train, bool(j)) for j in range(2))
        passed = not (rate["flags"] or close["flags"])
        mode = dict(ell=ell, rate=rate, close=close)
        if "early" in rate and "early" in close:
            spread = max(abs(rate[k]/close[k]-1) for k in ("theta", "early", "late"))
            mode["detector_spread"] = spread
            passed = passed and spread <= BAND
        mode["passed"] = passed
        result["profiles"].append(mode)
    result["conditional"] = [_products(result["profiles"], i) for i in range(5)]
    return result


def audit(rows):
    """Read campaign summaries. Every stop and every failed window stays visible."""
    rows = sorted(rows, key=lambda r: (r["level"], r["seed"]))
    if len({(r["level"], r["seed"]) for r in rows}) != len(rows):
        raise ValueError("duplicate trial")
    trials = [_trial(r) for r in rows]
    profiles = [m for t in trials for m in t["profiles"]]
    measured = [m for m in profiles if m["passed"]]
    by_degree = []
    for degree in range(5):
        bins = [t["conditional"][degree] for t in trials if t["conditional"]]
        complete = [b for b in bins if b["tested"] == b["possible"]]
        entry = dict(degree=degree, any=sum(b["tested"] > 0 for b in bins),
                     complete=len(complete))
        if complete:
            entry.update(longest_min_cycles=max(b["min_cycles"] for b in complete),
                         max_gain_change=max(b["max_gain_change"] for b in complete),
                         max_fractional_drift=max(b["max_fractional_drift"] for b in complete),
                         tau_writes_min=min(b["tau_writes_min"] for b in complete))
        by_degree.append(entry)
    resolved = sum(all("short" not in m[d]["flags"] and "theta" in m[d]
                       for d in ("rate", "close")) for m in profiles)
    summary = dict(trials=len(trials), eligible=sum(bool(t["profiles"]) for t in trials),
                   profiles=len(profiles), long_enough=resolved, passed=len(measured))
    if measured:
        channels = [m[k] for m in measured for k in ("rate", "close")]
        summary.update(
            longest_cycles=max(x["cycles"] for x in channels),
            max_fractional_drift=max(abs(x["late"]/x["early"]-1) for x in channels),
            max_gain_change=max(abs(x["amplitude_ratio"]-1) for x in channels),
            max_forecast_error=max(x["forecast_error"] for x in channels),
            max_detector_spread=max(m["detector_spread"] for m in measured),
            tau_writes_min=1/max(x["decay"]["gamma_max"] for x in channels),
        )
    return dict(summary=summary, by_degree=by_degree, trials=trials,
                tolerance=TOL, frequency_band=BAND,
                scope="Forced response only. Conditional products multiply envelopes. Bounds require the stated single-line model and residual tolerance.")
