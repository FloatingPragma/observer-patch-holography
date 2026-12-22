"""Enumerate the prespecified ordinary source histories and calculate the full shape Hessian."""

import hashlib
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import null_space, qr
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "ordinary_equilibrium"))
from surface import (  # noqa: E402
    CENTER,
    EDGES,
    FACES,
    GAIN,
    MATCH,
    coordinates,
    orbit_geometry,
    rigidity,
)
from sector_words import PAIR  # noqa: E402

BASE = np.eye(36).reshape(36, 12, 3)
VERTICES = np.eye(12)[EDGES[:, 0]] - np.eye(12)[EDGES[:, 1]]
EDGE_D = BASE[:, EDGES[:, 0]] - BASE[:, EDGES[:, 1]]
FA, FB, FC = [BASE[:, FACES[:, j]].transpose(1, 0, 2) for j in range(3)]
DA, DB = FB - FA, FC - FA
CROSS_2 = np.cross(DA[:, :, None], DB[:, None, :])
CROSS_2 += CROSS_2.transpose(0, 2, 1, 3).copy()
VA = np.cross(FB[:, :, None], FC[:, None, :])
VB = np.cross(FC[:, :, None], FA[:, None, :])
VC = np.cross(FA[:, :, None], FB[:, None, :])
GR_ORBITS = np.stack((PAIR[:, MATCH].sum(1), PAIR[:, ~MATCH].sum(1)), axis=1)
GR, INVERSE, COUNT = np.unique(
    GR_ORBITS.astype(int), axis=0, return_inverse=True, return_counts=True
)
GR_SUM2 = np.asarray(
    [PAIR[INVERSE == j].T @ PAIR[INVERSE == j] for j in range(len(GR))]
)
SELECT = np.sort(
    qr(rigidity(coordinates(CENTER, CENTER)), pivoting=True, mode="economic")[2][:30]
)
SCHEMES = {
    "AB": ((2 / 3, 1 / 2), (1 / 3, 1 / 2)),
    "clip": ((19 / 27, 5 / 9), (8 / 27, 4 / 9)),
}
CONDITIONS = sorted(
    ((a, b) for a, b in product(range(5), repeat=2) if a + b <= 4),
    key=lambda v: (sum(v), v),
)


def observations(kind, positive, negative):
    plus, minus = SCHEMES[kind]
    logs = positive * np.log(plus) + negative * np.log(minus)
    return (logs[0] - logs[1]) / 2, (logs[0] + logs[1]) / 2


def fields(kind, dimer, cross):
    return np.asarray([observations(kind, *hist) for hist in (dimer, cross)])


def geometry_derivatives(p):
    a, b, c = (p[FACES[:, j]] for j in range(3))
    ca, cb = b - a, c - a
    w = np.cross(ca, cb)
    lengths = np.linalg.norm(w, axis=1)
    n = w / lengths[:, None]
    dw = np.cross(DA, cb[:, None, :]) + np.cross(ca[:, None, :], DB)
    first = np.einsum("fdk,fk->fd", dw, n, optimize=False)
    proj = dw - first[:, :, None] * n[:, None, :]
    ha = (
        np.einsum("fik,fjk,f->ij", proj, proj, 1 / lengths, optimize=True)
        + np.einsum("fijk,fk->ij", CROSS_2, n, optimize=False)
    ) / 2
    raw = (
        np.einsum("fijk,fk->ij", VA, a, optimize=False)
        + np.einsum("fijk,fk->ij", VB, b, optimize=False)
        + np.einsum("fijk,fk->ij", VC, c, optimize=False)
    ) / 6
    gradv = (
        np.einsum("fik,fk->i", FA, np.cross(b, c), optimize=False)
        + np.einsum("fik,fk->i", FB, np.cross(c, a), optimize=False)
        + np.einsum("fik,fk->i", FC, np.cross(a, b), optimize=False)
    ) / 6
    return ha, raw + raw.T, gradv


def curvature(p, cov, J, eta, mu, gain=GAIN):
    delta = p[EDGES[:, 0]] - p[EDGES[:, 1]]
    lens = np.linalg.norm(delta, axis=1)
    r = rigidity(p)
    s = J / (gain * lens)
    js = np.kron(VERTICES.T @ (s[:, None] * VERTICES), np.eye(3)) - r.T @ (
        s[:, None] * r
    )
    ha, hv, gv = geometry_derivatives(p)
    g = eta * ha - mu * hv - js
    r = r / np.broadcast_to(gain, (30,))[:, None]
    sub = np.ix_(SELECT, SELECT)
    h = g[sub] - r[:, SELECT].T @ np.linalg.solve(cov, r[:, SELECT])
    tangent = null_space(gv[None, SELECT])
    dh = r[:, SELECT] @ tangent
    M = dh.T @ dh
    from scipy.linalg import eigvalsh

    # Unit norm is one unit of measured edge-mean variation.
    return eigvalsh(tangent.T @ h @ tangent, M)


def evaluate(kind, dimer, cross):
    pars = fields(kind, dimer, cross)
    j = pars[:, 0]
    ell = GR @ j
    weights = np.exp(ell - logsumexp(ell, b=COUNT))
    obs = (COUNT * weights) @ GR / np.array([6, 24])
    m = obs[0] * MATCH + obs[1] * (~MATCH)
    u, v = CENTER + GAIN * obs
    _, _, au, av, vu, vv = orbit_geometry(u, v)
    area_slope = au - av * vu / vv
    logevent = np.array([6, 24]) @ pars[:, 1] + logsumexp(ell, b=COUNT) - np.log(4096)
    row = {
        "bank": kind,
        "d": dimer,
        "c": cross,
        "log10_probability": round(logevent / np.log(10), 12),
        "fields": j.tolist(),
        "edge_means": obs.tolist(),
        "dA_du_at_V": float(area_slope),
    }
    if abs(area_slope) < 1e-10:
        row.update(
            status="isotropic"
            if max(abs(j - j[0])) < 1e-15
            else "unresolved_near_isotropic"
        )
        return row
    eta, mu = np.linalg.solve(
        [[au, -vu], [av, -vv]], [6 * j[0] / GAIN, 24 * j[1] / GAIN]
    )
    cov = np.einsum("g,gij->ij", weights, GR_SUM2) - m[:, None] * m
    if np.linalg.eigvalsh(cov)[0] < 4e-13:
        row.update(status="ill_conditioned", price=eta, mu=mu)
        return row
    eigen = curvature(coordinates(u, v), cov, np.where(MATCH, j[0], j[1]), eta, mu)
    row.update(
        price=eta,
        mu=mu,
        eigen_min=eigen[0],
        eigen_max=eigen[-1],
        status="positive_maximum"
        if eta > 0 and eigen[-1] < -1e-7
        else "negative_price"
        if eta <= 0
        else "indeterminate"
        if eigen[-1] <= 1e-7
        else "positive_saddle",
    )
    return row


def main():
    rows = [
        evaluate(k, d, c) for k in SCHEMES for d, c in product(CONDITIONS, repeat=2)
    ]
    if not any(r["status"] == "positive_maximum" for r in rows):
        for n in (5, 6, 8, 12, 16):
            for a, b in (
                ((1, n), (0, n)),
                ((0, n), (1, n)),
                ((n, 1), (n, 0)),
                ((n, 0), (n, 1)),
            ):
                rows.append(evaluate("AB", a, b))
    from collections import Counter

    out = {
        "design_sha256": hashlib.sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        "coordinate_rigidity_columns": SELECT.tolist(),
        "outcomes": rows,
    }
    (HERE / "grid.json").write_text(
        json.dumps(out, sort_keys=True, separators=(",", ":")) + "\n"
    )
    print(Counter(r["status"] for r in rows))
    accepted = sorted(
        (r for r in rows if r["status"] == "positive_maximum"),
        key=lambda r: -r["log10_probability"],
    )
    print("FIRST", accepted[:4])
    print(
        "Closest",
        sorted(
            (r for r in rows if r.get("price", 0) > 0 and "eigen_max" in r),
            key=lambda r: r["eigen_max"],
        )[:2],
    )


if __name__ == "__main__":
    main()
