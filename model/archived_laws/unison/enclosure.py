"""Brackets for the continuous surface and the corresponding probability bounds."""

import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, diags, eye
from scipy.sparse.linalg import eigsh, splu

from . import continuum, observer, reader
from .record_law import H, path, rotation

C_P = 3 / (4 * np.pi)
C = C_P**2 + 1 / 48
SIDE = 0.25
PAD = 2.0**-18


def matrices(mesh, side):
    """Two symmetric pencils. The second uses continuous piecewise linear functions."""
    u = mesh.ravel()
    v = np.roll(mesh, 1, axis=1).ravel()
    vertex = coo_matrix((np.ones(len(u)), (u, v))).tocsc()
    if (vertex != vertex.T).nnz or vertex.data.max() != 1:
        raise ValueError("invalid oriented mesh")
    D = diags(np.bincount(u).astype(float), format="csc")
    if np.min(D.diagonal()) < 5:
        raise ValueError("vertex degree")
    _, inv, counts = np.unique(
        np.sort(np.column_stack((u, v)), axis=1),
        axis=0,
        return_inverse=True,
        return_counts=True,
    )
    if np.any(counts != 2):
        raise ValueError("open or non-manifold edge")
    B = coo_matrix((np.ones(len(u)), (np.arange(len(u)) // 3, inv.ravel()))).tocsc()
    unit = eye(len(mesh), format="csc")
    return (4 / side**2 * (6 * unit - B @ B.T), unit), (
        8 / side**2 * (D - vertex),
        D + vertex,
    )


def inertia(K, M, t):
    """Count negative entries of a nearby congruence. Check its backward error."""
    A = (K - t * M).tocsc()
    lu = splu(
        A,
        permc_spec="MMD_AT_PLUS_A",
        diag_pivot_thresh=0,
        options=dict(SymmetricMode=True, Equil=False),
    )
    if not np.array_equal(lu.perm_r, lu.perm_c):
        raise ArithmeticError("asymmetric permutation")
    p = np.argsort(lu.perm_c)
    L = lu.L
    d = lu.U.diagonal()
    if not np.all(L.diagonal() == 1) or not np.all(np.isfinite(d)) or np.any(d == 0):
        raise ArithmeticError("bad factor")
    residual = A[p, :][:, p] - (L @ diags(d)) @ L.T
    err = float(abs(residual).sum(axis=1).max())
    scale = float((abs(L) @ (abs(d) * np.asarray(abs(L).sum(axis=0)).ravel())).max())
    width = int(np.bincount(L.indices).max())
    safety = 4 * (err + (4 * width + 20) * np.finfo(float).eps * scale)
    return int(np.sum(d < 0)), float(safety)


def spectrum(mesh, freq):
    for _ in range(2):
        mesh = continuum.split(mesh)
    lower, upper = matrices(mesh, SIDE)
    n = len(freq)
    vals = np.sort(
        eigsh(
            lower[0],
            k=n + 8,
            sigma=-0.02,
            which="LM",
            ncv=3 * (n + 8),
            v0=np.random.default_rng(533).normal(size=len(mesh)),
            return_eigenvectors=False,
            tol=1e-11,
        )
    )[1 : n + 1]
    groups = np.split(np.arange(n), np.flatnonzero(np.diff(freq) > 1e-7) + 1)
    out = []
    for group in groups:
        i, j = int(group[0]), int(group[-1])
        lo = (np.floor(vals[i] / PAD) - 1) * PAD
        hi = (np.ceil(freq[j] ** 2 / 1.5 / PAD) + 1) * PAD
        a, err = inertia(*lower, lo)
        b, err2 = inertia(*upper, hi)
        if a > i + 1 or b < j + 2 or not (0 < lo < hi and 0 < max(err, err2) < 0.001):
            raise ArithmeticError("rank or backward error")
        low = lo - max(PAD, err)
        high = hi + max(PAD, err2)
        out.append(
            dict(
                first=i + 1,
                last=j + 1,
                lower_shift=float(lo),
                upper_shift=float(hi),
                negative=[a, b],
                residual=[err, err2],
                low=float(low / (1 + C * SIDE**2 * low)),
                high=float(high),
            )
        )
    return out


def trajectory(k, s, drive, base, low, high):
    """KL upper bound via three noisy shears, uniform in the continuum bracket."""
    kick, drift = base
    dk = np.maximum(abs(low[0] - kick), abs(high[0] - kick))
    dx = np.maximum(abs(low[1] - drift), abs(high[1] - drift))
    mean = np.zeros((len(k), 2))
    cov = np.tile(1.5 * np.eye(2), (len(k), 1, 1))
    cost = np.zeros(len(k))
    result = []
    for force in drive:
        for i, shear, err, noise, push in [
            (1, kick, dk, s * k / 4, force),
            (0, drift, dx, s / 2, 0),
            (1, kick, dk, s * k / 4, 0),
        ]:
            j = 1 - i
            cost += 0.5 * err**2 * (cov[:, j, j] + mean[:, j] ** 2) / noise
            mean[:, i] += shear * mean[:, j]
            mean[:, i] += push
            cov[:, i, :] += shear[:, None] * cov[:, j, :]
            cov[:, :, i] += shear[:, None] * cov[:, :, j]
            cov[:, i, i] += noise
        result.append(cost.copy())
    return np.array(result)


def panel(data, cache):
    address = data["address"]
    n = data["modes"]
    if not n:
        return dict(address=address, modes=0)
    log, tape, _, receipt = observer.receive(address)
    if receipt != data["receipt"]:
        raise ValueError("different active record")
    inp = reader.basis_inputs(log, tape, reader.verify(log, tape)[0])
    k = inp["k"][1 : 1 + n]
    np.testing.assert_allclose(k, data["k"], atol=1e-11)
    f = np.asarray(log["faces"])
    key = tuple(map(tuple, f))
    if key not in cache:
        cache[key] = spectrum(f, np.array(data["double"]))
    bounds = cache[key]

    def endpoint(name):
        return np.sqrt(
            1.5
            * np.concatenate(
                [np.full(b["last"] - b["first"] + 1, b[name]) for b in bounds]
            )
        )

    low, high = endpoint("low"), endpoint("high")
    centre = rotation((low + high) / 2)
    args = (
        k,
        inp["s"],
        inp["y"][:, :n],
        inp["p"][:, 1 : 1 + n],
        inp["z"][:, :n],
        inp["d"][:, :n],
    )
    estimate = path(*args, centre)
    extra = trajectory(k, inp["s"], args[-1], centre, rotation(low), rotation(high))
    direct = trajectory(
        k,
        inp["s"],
        args[-1],
        (-H * k / 2, np.full(n, H)),
        rotation(low),
        rotation(high),
    )
    rows = []
    for r in data["rows"]:
        t, m = r["passes"], r["modes"]
        a, b = estimate[t - 1, :m, 0].sum(), extra[t - 1, :m].sum()
        c = direct[t - 1, :m].sum()
        rows.append(
            dict(
                cut=r["cut"],
                modes=m,
                passes=t,
                centre_kl=float(a),
                enlarged_remainder=float(b),
                enlarged_direct=float(c),
                tv_upper=float(
                    min(1.0, np.sqrt(a / 2) + np.sqrt(b / 2), np.sqrt(c / 2))
                ),
            )
        )
    return dict(address=address, receipt=receipt, modes=n, spectrum=bounds, rows=rows)


def run():
    cache = {}
    data = json.loads(Path(__file__).with_name("record_law.json").read_text())
    return [panel(d, cache) for d in data]


if __name__ == "__main__":
    result = run()
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    for d in result:
        for r in d.get("rows", []):
            if r["passes"] in (8, 32, d["receipt"]["last_repair"]):
                print(d["address"], r["cut"], r["passes"], round(r["tv_upper"], 5))
