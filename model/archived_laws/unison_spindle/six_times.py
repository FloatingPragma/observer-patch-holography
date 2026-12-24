"""Timing from the post-interaction measurement window, with strength left free."""

import json

import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.stats import chi2, norm
from . import six_ranges as ranges
from .clock import HERE


def observations(data, combine=False):
    y = np.asarray(data["values"])
    cov = np.asarray(data["cov"])
    if combine:
        # Opposite strengths may differ, but summing preserves a common centroid.
        M = ranges.MATCH.T
        y = M @ y
        K = np.kron(M, np.eye(2))
        cov = K @ cov @ K.T
    a, b = y.T
    return a, b, cov[::2, ::2], cov[::2, 1::2], cov[1::2, 1::2]


def loss(data, t):
    """Exact Gaussian squared error after projecting out a strength per link."""
    a, b, V, C, W = data
    h = np.broadcast_to(np.asarray(t) - 16.5, a.shape)
    cov = W - C * h[:, None] - C.T * h[None, :] + V * np.outer(h, h)
    r = b - h * a
    z = np.linalg.solve(cov, r)
    return r @ z, 2 * z * (-a + C @ z - V @ (h * z))


def intervals(data):
    # Invert (b-ha)^2 <= z^2 Var(b-ha) in the physical window.
    a, b, V, C, W = data
    q = norm.isf(0.025) ** 2
    out = []
    for u, v, w in zip(
        a * a - q * V.diagonal(), -2 * a * b + 2 * q * C.diagonal(), b * b - q * W.diagonal()
    ):
        cuts = [-15.5, 15.5] + [
            float(x.real) for x in np.roots([u, v, w]) if x.imag == 0 and abs(x.real) < 15.5
        ]
        cuts.sort()
        ok = [
            [x + 16.5, y + 16.5]
            for x, y in zip(cuts, cuts[1:])
            if np.polyval([u, v, w], (x + y) / 2) <= 0
        ]
        out.append(ok)
    return out


def train_model(rows):
    train = [
        (observations(r["other"], True), np.array(r["angles"])[ranges.LEFT, ranges.RIGHT])
        for r in rows
    ]

    def total(theta):
        val, grad = 0.0, np.zeros(2)
        for data, d in train:
            X = np.column_stack([1 - d / np.pi, d / np.pi])
            v, g = loss(data, X @ theta)
            val += v
            grad += g @ X
        return val, grad

    def solve(x):
        return minimize(total, x, jac=True, method="L-BFGS-B", bounds=[(1, 32)] * 2)

    sol = min((solve([x, y]) for x in (1, 16, 32) for y in (1, 16, 32)), key=lambda r: r.fun)
    stationary = minimize_scalar(lambda x: total([x, x])[0], bounds=(1, 32), method="bounded")
    return dict(
        offset=sol.x[0],
        per_radian=np.diff(sol.x)[0] / np.pi,
        at_pi=sol.x[1],
        loss=sol.fun,
        constant=stationary.x,
        constant_loss=stationary.fun,
        improvement=stationary.fun - sol.fun,
        converged=bool(sol.success),
    )


def locate(data, cal, dim):
    """Use the fourteen reciprocal measurements alone. Distances in equivalent writes."""
    start = cal["offset"]
    direction = np.sign(cal["per_radian"])

    def objective(v):
        X = v.reshape(-1, dim)
        delta = X[ranges.LEFT] - X[ranges.RIGHT]
        d = np.linalg.norm(delta, axis=1)
        t = start + direction * d
        val, g = loss(data, t)
        outside = t - np.clip(t, 1, 32)
        weight = direction * (g + 2000 * outside) / np.maximum(d, 1.0e-12)
        gradient = np.zeros_like(X)
        np.add.at(gradient, ranges.LEFT, weight[:, None] * delta)
        np.add.at(gradient, ranges.RIGHT, -weight[:, None] * delta)
        return val + 1000 * (outside @ outside), gradient.ravel()

    rng = np.random.default_rng(20261219)
    results = [
        minimize(
            objective,
            rng.normal(size=6 * dim) * 3,
            jac=True,
            method="L-BFGS-B",
            options=dict(maxiter=1500),
        )
        for _ in range(12)
    ]
    best = min(results, key=lambda r: r.fun)
    X = best.x.reshape(-1, dim)
    # Restore feasibility after the smooth penalty fit, including the
    # held pair. Only the preassigned measurement window supplies this bound.
    extent = (32 - start) if direction > 0 else (start - 1)
    diameter = np.linalg.norm(X[:, None, :] - X[None, :, :], axis=2).max()
    X = X * min(1.0, extent / max(diameter, 1.0e-12))
    time = start + direction * np.linalg.norm(X[4] - X[5])
    return dict(
        time=time,
        in_window=bool(1 - 1.0e-10 <= time <= 32 + 1.0e-10),
        loss=objective(X.ravel())[0],
        centred_on_0=(X - X[4]).tolist(),
        centred_on_319=(X - X[5]).tolist(),
        converged=bool(best.success),
    )


def freeze(panel, cal, surface_angle):
    data = observations(panel, True)
    plane, space = [locate(data, cal, n) for n in (2, 3)]
    times = dict(
        surface=cal["offset"] + cal["per_radian"] * surface_angle,
        plane=plane["time"],
        space=space["time"],
        constant=cal["constant"],
    )
    return dict(times=times, plane=plane, space=space, intervals=intervals(data))


def report(records):
    model = train_model([r for r in records.values() if r["group"] == "fit"])
    frozen = {
        k: freeze(r["other"], model, r["angles"][4][5])
        for k, r in records.items()
        if r["group"] == "check"
    }
    score = {}
    profile = []
    for k, pre in frozen.items():
        h = observations(records[k]["held"])
        pre["held_intervals"] = intervals(h)
        pre["held_chi2"] = {name: loss(h, t)[0] for name, t in pre["times"].items()}
        pre["held_window"] = [loss(h, t)[0] for t in range(1, 33)]
        profile.append(pre["held_window"])
    for name in ("surface", "plane", "space", "constant"):
        total = sum(s["held_chi2"][name] for s in frozen.values())
        score[name] = dict(chi2=total, dof=2 * len(frozen), upper=chi2.sf(total, 2 * len(frozen)))
    return dict(
        calibration=model,
        checks=frozen,
        scores=score,
        common_lag_chi2=np.sum(profile, axis=0).tolist(),
    )


if __name__ == "__main__":
    data = json.loads((HERE / "six_moments.json").read_bytes())
    (HERE / "six_times.json").write_text(json.dumps(report(data), allow_nan=False, indent=2) + "\n")
