"""Pair an observed dipole contrast with exact static range and speed certificates."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from scipy.stats import norm

from . import moment, radial
from .survey import HERE, SEEDS, load

Z = float(norm.isf(0.01 / 10))


def solve(arcs, c):
    i, j = arcs.nonzero()
    n, m = len(c), len(i)
    k = np.arange(m)
    D = csr_matrix(
        (np.tile([1, -1], m), (np.column_stack((j, i)).ravel(), np.repeat(k, 2))),
        shape=(n, m),
    )
    sol = linprog(np.ones(m), A_eq=D, b_eq=c, method="highs-ds")
    if not sol.success:
        raise ValueError(sol.message)
    return np.rint(sol.x).astype("<i8"), np.rint(sol.eqlin.marginals).astype("<i8")


def check(arcs, c, flow, potential):
    # Arbitrary-precision arithmetic. Only integer witnesses enter the bound.
    i, j = arcs.nonzero()
    if any(v.dtype.kind != "i" for v in (c, flow, potential)):
        raise ValueError("not an integer witness")
    net = [0] * len(c)
    values = potential.tolist()
    if len(values) != len(c):
        raise ValueError("wrong number of potentials")
    total = 0
    for a, b, v in zip(i.tolist(), j.tolist(), flow.tolist(), strict=True):
        if v < 0 or values[b] - values[a] > 1:
            raise ValueError("infeasible certificate")
        net[a] -= v
        net[b] += v
        total += v
    if net != c.tolist() or total != sum(
        a * b for a, b in zip(net, values, strict=True)
    ):
        raise ValueError("unbalanced or suboptimal certificate")
    return total


def select(q, rows, arcs, basis):
    g = radial.distances(arcs)
    h = radial.distances(arcs.T.tocsr())
    finite = (g < len(g)) & (h < len(g))
    keep = rows[~np.any(q[rows][:, ~finite] != 0, axis=1)]
    table = q[keep]
    x = table @ basis
    eig, V = np.linalg.eigh(moment.centered(x).T @ moment.centered(x))
    if eig[-1] - eig[-2] < 1e-7:
        raise ValueError("unresolved reference axis")
    axis = V[:, -1]
    axis *= np.sign(axis[np.argmax(abs(axis))])
    z = np.rint(1_000_000 * (x @ axis)).astype(np.int64)
    n = len(z)
    if n * n * 2 * int(np.max(abs(z))) >= 2**63:
        raise OverflowError("use wider integer weights")
    w = n * z - z.sum()
    c = table.T @ w
    assert sum(w.tolist()) == sum(c.tolist()) == 0
    return keep, axis, w, c


def estimate(q, rows, arcs, basis, cov, y, cert=None):
    keep, axis, w, c = select(q, rows, arcs, basis)
    if cert is None:
        p, g = solve(arcs, c)
        a, h = solve(arcs, -c)
        cert = dict(forward=p, reverse=a, g=g, h=h)
    f = check(arcs, c, cert["forward"], cert["g"])
    r = check(arcs, -c, cert["reverse"], cert["h"])
    assert f + r > 0
    # Use doubles for meter arithmetic, integers above for optimization.
    wf = w.astype(float)
    measured = float(wf @ (y[keep] @ axis))
    predict = float(c @ (basis @ axis))
    se = float(np.sqrt((wf @ wf) * (axis @ cov @ axis)))
    limit = max(0.0, measured - Z * se)
    mass = sum(max(v, 0) for v in c.tolist())
    return dict(
        used=len(keep),
        axis=axis.tolist(),
        coefficients=sha256(c.astype("<i8").tobytes()).hexdigest(),
        forward=f,
        reverse=r,
        positive=mass,
        contrast=measured,
        prediction=predict,
        se=se,
        lower_speed=2 * limit / (f + r),
        lower_span=limit / mass,
    ), cert


def history(seed, save):
    p, q, _ = load(seed)
    basis, cov, y = moment.archived(seed)
    arcs = radial.graph(p)
    i, j = arcs.nonzero()
    U = basis[:, :3]
    speed = float(np.max(np.linalg.norm(U[i] - U[j], axis=1)))
    rows = dict(surface_max=speed)
    for name, idx in zip(("all", "pair"), moment.split(q, p), strict=True):
        file = f"{seed}-{name}-flow.npz"
        if save is not None:
            result, cert = estimate(q, idx, arcs, U, cov[:3, :3], y[:, :3])
            np.savez_compressed(save / file, **cert)
        else:
            with np.load(HERE / file, allow_pickle=False) as archive:
                result, _ = estimate(
                    q, idx, arcs, U, cov[:3, :3], y[:, :3], dict(archive)
                )
        rows[name] = result
    return rows


def run(save=None):
    return dict(
        plan=sha256((HERE / "MOTION_PLAN.md").read_bytes()).hexdigest(),
        moment=sha256((HERE / "moment.json").read_bytes()).hexdigest(),
        cutoff=Z,
        histories={seed: history(seed, save) for seed in SEEDS},
    )


if __name__ == "__main__":
    args = sys.argv[1:]
    print(json.dumps(run(Path(args[0]) if args else None), indent=1, allow_nan=False))
