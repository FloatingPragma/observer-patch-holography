"""Compare histories with causal motion and eventual reports to the central clock."""

import json
from math import pi

import numpy as np

from .rail_motion import read
from .registration import HERE, digest


def norm(X):
    return np.linalg.norm(X, axis=-1)


def speeds(T, X, k, fixed):
    """Exact thresholds on point data. fixed is the meaning assigned to X."""
    if fixed not in ("proper", "comoving") or k < 0 or np.any(np.diff(T) <= 0):
        raise ValueError("Use ordered records on a flat or expanding chart")
    if not k:
        return norm(np.diff(X, axis=1)) / np.diff(T), np.zeros_like(T)
    Y = X if fixed == "comoving" else X * np.exp(-k * T)[..., None]
    return norm(np.diff(Y, axis=1)) * k / (-np.diff(np.exp(-k * T))), k * np.exp(
        k * T
    ) * norm(Y)


def enclosure(T, X, time, space, k, fixed):
    point, reports = speeds(T, X, k, fixed)
    a, b = T[:, :-1], T[:, 1:]
    if np.min(b - a) <= 2 * time:
        raise ValueError("Unresolved order")
    delta = norm(np.diff(X, axis=1))
    lo, hi = np.maximum(delta - 2 * space, 0), delta + 2 * space
    if not k:
        bottom = lo / (b - a + 2 * time)
        top = hi / (b - a - 2 * time)
        inf = sup = reports
    elif fixed == "comoving":
        bottom = k * lo / (np.exp(-k * (a - time)) - np.exp(-k * (b + time)))
        top = k * hi / (np.exp(-k * (a + time)) - np.exp(-k * (b - time)))
        inf = k * np.exp(k * (T - time)) * np.maximum(0, norm(X) - space)
        sup = k * np.exp(k * (T + time)) * (norm(X) + space)
    else:
        # In proper coordinates the velocity vector divided by k is
        # X_i + (X_i-X_j)/(exp(k*dt)-1). Bound the varying coefficient.
        u = 1 / np.expm1(k * (b - a))
        low = 1 / np.expm1(k * (b - a + 2 * time))
        high = 1 / np.expm1(k * (b - a - 2 * time))
        margin = k * ((1 + 2 * high) * space + np.maximum(u - low, high - u) * delta)
        bottom, top = np.maximum(0, point - margin), point + margin
        inf = k * np.maximum(0, norm(X) - space)
        sup = k * (norm(X) + space)

    def maxima(u, v, w):
        return [float(z.max()) for z in (u, v, w)]

    return {
        "travel": maxima(bottom, point, top),
        "eventual_report": maxima(inf, reports, sup),
        "steps_excluding_one": int((bottom > 1).sum()),
    }


def echo(T, X, k, fixed, c):
    """Return radar data for instantaneous reflection at each event."""
    R = norm(X)
    if fixed == "comoving":
        R = R * np.exp(k * T)
    z = R / c
    if not k:
        return T - z, T + z
    if np.any(k * z >= 1):
        raise ValueError("A reflection is beyond the reporting horizon")
    return T - np.log1p(k * z) / k, T - np.log1p(-k * z) / k


def invert(left, right, k, c):
    half = (right - left) / 2
    if not k:
        return (right + left) / 2, c * half
    return -np.log((np.exp(-k * left) + np.exp(-k * right)) / 2) / k, c * np.tanh(
        k * half
    ) / k


def make():
    data = read("rail_history")
    results = {}
    for name, b in data["panels"].items():
        E = np.asarray(b["events"])
        T, X = E[:, :, 0], E[:, :, 1:]
        cases = {}
        for mode, k, fixed in (
            ("flat", 0, "proper"),
            ("expanding_comoving", 2 * pi, "comoving"),
            ("expanding_proper", 2 * pi, "proper"),
        ):
            row = enclosure(T, X, b["time_radius"], b["space_radius"], k, fixed)
            c = float(np.ceil(1.1 * max(row["travel"][2], row["eventual_report"][2])))
            left, right = echo(T, X, k, fixed, c)
            s, R = invert(left, right, k, c)
            Y = R if fixed == "proper" else R * np.exp(-k * s)
            err = max(abs(s - T).max(), abs(Y - norm(X)).max())
            assert err < 1e-12
            # For the same spatial units a mirror at one initial unit
            # from G gives this independent, conditional optical reading.
            row.update(
                k=k,
                example_speed=c,
                radar_inverse_error=float(err),
                predicted_first_unit_return=(-np.log1p(-2 * k / c) / k if k else 2 / c),
            )
            cases[mode] = row
        results[name] = cases
    return {
        "source": data["source"],
        "history_sha256": digest(HERE / "rail_history.json"),
        "scope": "2b. Only if marked visits track one causal signal. Calibrated G time, assumed length and expansion. Echoes are predictions.",
        "bounds": "lower, displayed estimate, upper. Travel requires at least this speed. Eventual report requires strictly more.",
        "panels": results,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
