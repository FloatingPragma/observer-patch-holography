"""Predict measured long waves from the continuum equation on the received surface."""

from pathlib import Path
import json

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh

from . import observer, reader
from ..chime_v2.native_monitor import basis, estimate


def split(faces):
    """Refine each received equilateral triangle for the *decoder* only."""
    pairs = np.stack((faces, np.roll(faces, -1, axis=1)), axis=-1)
    _, mid = np.unique(
        np.sort(pairs.reshape(-1, 2), axis=1), axis=0, return_inverse=True
    )
    mid = mid.reshape(faces.shape) + faces.max() + 1
    return np.concatenate(
        [np.stack((faces, mid, np.roll(mid, 1, axis=1)), axis=-1).reshape(-1, 3), mid]
    )


def eigenvalues(faces, count, subdivisions):
    """Conforming linear elements with consistent mass, in original edge units."""
    for _ in range(subdivisions):
        faces = split(faces)
    a = 2.0 ** (-subdivisions)
    n = faces.max() + 1
    a1, a2 = faces.ravel(), np.roll(faces, 1, axis=1).ravel()
    adjacency = coo_matrix((np.ones(len(a1)), (a1, a2)), shape=(n, n)).tocsr()
    degree = diags(np.bincount(a1), dtype=float)
    stiffness = (degree - adjacency) / np.sqrt(3)
    mass = (degree + adjacency) * (np.sqrt(3) * a * a / 24)
    rng = np.random.default_rng(533)
    result = np.sort(
        eigsh(
            stiffness,
            k=count + 8,
            M=mass,
            sigma=-0.02,
            which="LM",
            ncv=min(n, 3 * (count + 8)),
            v0=rng.normal(size=n),
            return_eigenvectors=False,
            tol=1e-11,
        )
    )
    if abs(result[0]) > 1e-9 or result[1] <= 0:
        raise ValueError("bad mesh")
    return result[1 : count + 1]


def forecast(x, z, p, F, k, w, h, r):
    """From the opening and midpoint readings, conditional on later recorded gains."""
    # x is the projected gradient, p the midpoint rate. Work in corner units.
    start = (x[1:] + z[:-1]) / 2
    m = len(x) - r
    q = start[:m] / np.sqrt(k)
    u = p[1 : m + 1]
    target = z[r:]

    def predict(theta):
        v = (u + np.sin(theta / 2) * theta / h * q) / np.cos(theta / 2)
        term = q * np.cos(r * theta) + h * r * np.sinc(r * theta / np.pi) * v
        kicks = np.zeros_like(q)
        for j in range(1, r):
            kicks += (
                h * (r - j) * np.sinc((r - j) * theta / np.pi) * F[1 + j : m + 1 + j]
            )
        return (term * np.sqrt(k), kicks * np.sqrt(k))

    base, kicks = predict(h * w)
    finite = predict(np.full_like(w, 0.0))

    def mse(pred):
        return float(np.mean((target - pred) ** 2))

    return dict(
        lag=r,
        windows=m,
        entries=int(target.size),
        continuum=mse(base + kicks),
        no_later_gain=mse(base),
        reversed_gain=mse(base - kicks),
        stationary=mse(start[:m]),
        no_restoring_force=mse(sum(finite)),
        zero=mse(0.0),
    )


def forward(X, Z, P, k, w, h, r, width=16, start=None, local=None):
    """Use only complete earlier writes. A moving window supplies two initial data."""
    stop = len(X)
    ends = np.arange(max(width, stop // 2 if start is None else start), stop - r + 1)
    if not len(ends) or not np.isfinite(h) or h <= 0:
        return dict(lag=r, windows=0)
    t = np.arange(-width, 0)
    target = Z[ends + r - 1]
    pred = np.zeros_like(target)
    flip = np.zeros_like(target)
    flat = np.zeros_like(target)
    for i, (a, b) in enumerate(zip(k, w)):
        u = t * h * b
        v = u + h * b
        m = (u + v) / 2
        design = np.vstack(
            (
                np.column_stack((np.cos(u), np.sin(u))),
                np.column_stack((np.cos(v), np.sin(v))),
                np.column_stack((-np.sin(m), np.cos(m))) * b * np.sqrt(2 / a),
            )
        )
        weights = np.array([np.cos(r * h * b), np.sin(r * h * b)]) @ np.linalg.pinv(
            design
        )
        ids = ends[:, None] + t
        pos = np.column_stack((X[ids, i], Z[ids, i]))
        trend = pos @ weights[: 2 * width]
        velocity = np.sqrt(2) * P[ids, i] @ weights[2 * width :]
        pred[:, i] = trend + velocity
        flip[:, i] = trend - velocity
        flat[:, i] = pos.mean(axis=1)

    def mse(p):
        return float(np.mean((target - p) ** 2))

    loc = {}
    if local is not None:
        edge, target_all = local
        measured = target_all[ends + r - 1]
        loc = dict(
            raw_local_mse=float(np.mean((measured - pred @ edge.T) ** 2)),
            raw_local_zero=float(np.mean(measured**2)),
            first_issued=int(ends.min() + r - 8),
            last_issued=int(ends.max() + r - 8),
            first_target=int(ends.min() + r),
            last_target=int(ends.max() + r),
        )
    per_mode = ((target - pred) ** 2 - target**2).mean(axis=0)
    by_shell = [float(per_mode[k.round(8) == q].mean()) for q in np.unique(k.round(8))]
    return dict(
        lag=r,
        **loc,
        windows=len(ends),
        entries=int(target.size),
        continuum=mse(pred),
        zero=mse(0.0),
        constant=mse(flat),
        reversed_rate=mse(flip),
        improvement_over_zero_by_shell=(-np.array(by_shell)).tolist(),
    )


def fit(level=3, who=0):
    log, tape, _, receipt = observer.receive(level, who)
    J = reader.verify(log, tape)[0]
    faces = np.array(log["faces"])
    k, V, E = basis(faces)
    X = (tape["lo"] + tape["hi"]) @ E / 2
    Z = tape["close"] @ E
    P = tape["rate"] @ V
    F = (J @ E) * np.sqrt(k)
    fit = estimate(k, X, Z, P, k >= 6, F)
    m = len(X) // 2
    early = estimate(k, X[:m], Z[:m], P[:m], k >= 6, F[:m])
    start = 32
    live = estimate(k, X[:start], Z[:start], P[:start], k >= 6, F[:start])
    delay = receipt["last_receipt"] - receipt["last_repair"]
    h = fit["h"]
    band = k < 1
    if not band.any():
        return dict(level=level, receipt=receipt, held_modes=0)
    k, X, Z, P, F = k[band], X[:, band], Z[:, band], P[:, band], F[:, band]
    # Unit speed on rescaled time. Conversion back to counts uses training only.
    from ..chime import memory

    local_edges = memory.chart(log)[2][who]
    panel = (E[local_edges][:, band], tape["close"][:, local_edges])
    first, last = [np.sqrt(1.5 * eigenvalues(faces, len(k), j)) for j in (1, 2)]
    shell, group = np.unique(k.round(8), return_inverse=True)
    m = len(X)

    def peaks(permutation):
        power = sum(
            abs(np.fft.rfft(a[permutation], axis=0))[1:] ** 2
            for a in (X, Z, np.sqrt(2) * P)
        )
        return np.array(
            [1 + np.argmax(power[:, group == g].sum(axis=1)) for g in range(len(shell))]
        )

    obs = peaks(slice(None))
    shuffled = peaks(np.random.default_rng(818).permutation(m))

    def bins(u):
        return (
            np.array([np.mean(u[group == g]) for g in range(len(shell))])
            * m
            * h
            / (2 * np.pi)
        )

    prediction = bins(last)
    quadratic = prediction**2
    quadratic *= (quadratic @ obs) / (quadratic @ quadratic)

    def mae(x):
        return float(np.abs(x).mean())

    return dict(
        level=level,
        receipt=receipt,
        training=fit,
        speed_edges_per_commit=float(h * np.sqrt(1.5)),
        held_modes=len(k),
        shell_k=shell.tolist(),
        observed=obs.tolist(),
        predicted=prediction.tolist(),
        mesh_change_bins=float(max(abs(bins(first) - prediction))),
        mean_error_bins=mae(obs - prediction),
        worst_error_bins=float(max(abs(obs - prediction))),
        shuffled_error_bins=mae(shuffled - prediction),
        fitted_quadratic_bins=mae(quadratic - obs),
        first_half_training=early,
        version_delay=delay,
        live_training=live,
        live=forward(X, Z, P, k, last, live["h"], delay + 8, start=start, local=panel),
        forward=[
            forward(X, Z, P, k, last, early["h"], r) for r in (1, 2, 4, 8, 16, 32)
        ],
        forecasts=[
            forecast(X, Z, P, F, k, last, h, r) for r in (1, 2, 4, 8, 16, 32) if r < m
        ],
    )


if __name__ == "__main__":
    result = [fit(L) for L in (1, 2, 3, "repeat", "prospective")]
    (Path(__file__).parent / "continuum.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    for row in result[-2:]:
        print(row["receipt"], row["forward"][3])
