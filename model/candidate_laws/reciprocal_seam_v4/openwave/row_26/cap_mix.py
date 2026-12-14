"""Local entropy under two opposite preparations of a Level 3 cap."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import helmert

from ..joint_field import sphere_field as sf

OUT = Path(__file__).with_suffix(".json")
ANGLES = (0.15, 0.175, 0.225, 0.30, 0.35)


def symp(m):
    x, y = np.split(m, 2, axis=-1)
    return np.concatenate((-y, x), axis=-1)


def chart_data():
    chart, link, _, src = sf.sphere_input.build(False)
    out, _ = sf.coordinates(chart, chart.index[link])
    tri = out["axes"][:, :3]
    sky = tri / np.linalg.norm(tri, axis=1)[:, None]
    radial = np.arccos(np.clip(sky @ sky[40], -1, 1))
    nu = out["omega"]
    scale = np.r_[1 / np.sqrt(nu), np.sqrt(nu)]
    z = out["transform"][0, :, -1] / scale
    return src, out, radial, z, np.tile(nu, 2)


def cap(out, ids):
    root = np.sqrt(out["area"][ids])[:, None]
    axes = out["axes"][ids]
    c = helmert(len(ids), full=True)
    q = c[1:] @ (axes / root) / np.sqrt(out["omega"])
    p = c @ (axes * root) * np.sqrt(out["omega"])
    zero = np.zeros_like
    # q differences, flux differences, total flux divided by sqrt(size)
    v = np.vstack((p[1:], p[:1]))
    return np.block([[q, zero(q)], [zero(v), v]])


def lift(m, d):
    a = symp(m)
    inv = np.linalg.inv(a @ a.T)
    p = a.T @ (inv @ d)
    perpendicular = m.T - a.T @ inv @ (a @ m.T)
    b = perpendicular @ np.linalg.solve(m @ perpendicular, d)
    assert np.linalg.norm(a @ b) < 1e-10 and np.linalg.norm(m @ b - d) < 1e-10
    return p, b


def signed(p, b, t):
    """Return S−I for S = exp(ΩH s) realising local covariance change t."""
    alpha = -b @ symp(p)
    assert alpha > 0
    eta = 2 * t / (1 + np.sqrt(1 + 2 * (b @ b) * t))
    # Ωp and Ωb are eigenvectors, with rates alpha and -alpha.
    return -np.outer(symp(p), b) * eta - np.outer(symp(b), p) * eta / (1 + alpha * eta)


def slope(m, d):
    n = len(m) // 2
    v = m @ m.T / 2
    x = v[:n, :n]
    w = v[n:-1, -1] / v[-1, -1]
    y = v[n:-1, n:-1] - np.outer(w, w) * v[-1, -1]
    L = np.linalg.cholesky(x)
    val, u = np.linalg.eigh(L.T @ y @ L)
    mu = np.sqrt(val)
    q = u.T @ np.linalg.solve(L, d[:n])
    p = u.T @ L.T @ (d[n:-1] - d[-1] * w)
    assert min(mu) > 0.50002
    oscillator = (mu * q * q + p * p / mu) @ np.arctanh(0.5 / mu)
    centre = d[-1] ** 2 / (2 * v[-1, -1])
    return float(oscillator + centre), float(centre), float(min(mu))


def read():
    src, out, r, z, prices = chart_data()
    assert min(abs(r[:, None] - ANGLES).flat) > 0.00001
    m = cap(out, np.flatnonzero(r < ANGLES[-1]))
    d = m @ z
    p, b = lift(m, d)
    t = 0.001
    change = signed(p, b, t)
    extra = []
    for sign in [-1, 1]:
        diff = signed(p, b, t * sign)
        extra.append(
            float(prices @ (2 * np.diag(diff) + np.sum(diff * diff, axis=1)) / 4)
        )
    rows = []
    for angle in ANGLES:
        ids = np.flatnonzero(r < angle)
        a = cap(out, ids)
        j = a @ z
        k, centre, mu = slope(a, j)
        y = a + a @ change
        assert np.linalg.norm((y @ y.T - a @ a.T) / 2 - t * np.outer(j, j)) < 1e-11
        assert np.linalg.norm(symp(y) @ y.T - symp(a) @ a.T) < 1e-11
        if angle > 0.15:
            assert abs(j[-1]) < 1e-11
        rows.append(
            dict(
                angle=angle,
                faces=ids.tolist(),
                entropy_slope=k,
                central_slope=centre,
                least_symplectic=mu,
            )
        )
    return dict(
        source=src,
        caps=rows,
        R_over_c=float(np.sqrt(2 / np.mean(out["omega"][:3] ** 2))),
        negative_radius=float(0.5 / (b @ b)),
        global_energy_slope=float(prices @ (z * z) / 2),
        signed_energy_slope=0,
        signed_cost_at_minus_plus_milli=extra,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
