"""Support-free lower bounds on four paid stops with imperfect separation."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize

from . import free_pair_gap as lines, paid_breakup as paid

OUT = Path(__file__).with_suffix(".json")
WEIGHTS = dict(
    N=[[257, 326, 417, 0], [275, 361, 0, 364], [353, 0, 312, 335], [0, 223, 383, 394]],
    P=[[264, 311, 425, 0], [278, 379, 0, 343], [358, 0, 308, 334], [0, 214, 385, 401]],
)
PENALTY = dict(N=0.2, P=0.55)
UNIT = 10**9


def midpoint(g, v, start):
    # A basis change only. Put the calculation between the second and third turns.
    h = [g.generator(r) for r in paid.layers(start)]
    u = [g.layer(r) for r in paid.layers(start)]
    h[0] = u[1] @ h[0] @ u[1].conj().T
    h[3] = u[2].conj().T @ h[3] @ u[2]
    prefix = u[1] @ u[0]
    return prefix @ v, h, prefix


def compression(w, h, s):
    # Q is the complement of the release event transported to the midpoint.
    x = h @ w
    m = w.conj().T @ x
    r = (x - w @ m).toarray(order="C")
    z = h @ r
    z -= w @ (w.conj().T @ z)
    rr = r.conj().T @ r
    rz = r.conj().T @ z
    zz = z.conj().T @ z
    # A is only a proposal. Use the actual completed squares for the proof.
    a = -np.linalg.solve(zz + s * rz + 1e-6 * np.eye(len(rr)), rz.conj().T)
    residual = rr + rz @ a + (rz @ a).conj().T + a.conj().T @ zz @ a
    result = m.toarray() - a.conj().T @ rz @ a - residual / s
    assert np.linalg.norm(result - result.conj().T, np.inf) < 1e-9
    return (result + result.conj().T) / 2


def trial(w, prices, h, ray):
    # Restrict a search for an inexpensive challenge to a few directions.
    x = w @ ray
    basis = np.stack([a @ x for a in prices], axis=1)
    for _ in range(3):
        basis -= w @ (w.conj().T @ basis)
        basis = np.column_stack([basis, h @ basis[:, -4:]])
    basis -= w @ (w.conj().T @ basis)
    trial = np.column_stack([x, basis])
    gram = (trial.conj().T @ trial).real
    cap = 1.260
    cost = np.stack([(trial.conj().T @ (a @ trial)).real - cap * gram for a in prices])

    def hit(c):
        z = np.r_[1, c]
        return -np.einsum("i,jik,k->j", z, cost, z)

    def jac(c):
        return -2 * (cost @ np.r_[1, c])[:, 1:]

    def fun(c):
        z = np.r_[1, c]
        return z @ gram @ z, 2 * (gram @ z)[1:]

    search = minimize(
        fun,
        np.zeros(gram.shape[0] - 1),
        jac=True,
        method="SLSQP",
        constraints=[dict(type="ineq", fun=hit, jac=jac)],
        options=dict(ftol=1e-11, maxiter=400),
    )
    return trial @ np.r_[1, search.x]


def example(g, v, w, prices, h, ray, prefix, j):
    if j == 3:
        a = (0.12382906, 0.31934337, 0.36471963, 0.38855896)
        kernel = w @ w.conj().T - sum(q * r for q, r in zip(a, prices, strict=True))
        _, out = eigsh(
            kernel,
            k=1,
            which="LA",
            tol=1e-9,
            v0=np.ones(w.shape[0], complex),
            maxiter=600,
        )
        x = out[:, 0]
    else:
        x = trial(w, prices, h, ray)
    y = prefix.conj().T @ x
    y /= np.linalg.norm(y)
    gap = abs(np.linalg.norm(v.T @ y)) ** 2
    rows = []
    for layer in paid.layers(j):
        rows.append(
            paid.digits(
                [
                    g.y @ abs(y) ** 2,
                    *[np.linalg.norm(y - g.gates[k][0] @ y) ** 2 / 4 for k in layer],
                ]
            )
        )
        y = g.layer(layer) @ y
    return dict(success=round(gap * UNIT), visits=rows)


def run():
    raw = paid.OUT.read_bytes()
    info = json.loads(raw)
    chart = paid.f.cuts.s.wiring(False)
    assert all(info[k] == v for k, v in chart.items())
    result = dict(**chart, unit=UNIT, peak_sha256=sha256(raw).hexdigest())
    for side, path in [("N", lines.N_PHASE), ("P", lines.P_PHASE)]:
        g, all_columns = paid.f.panel(side)
        v = all_columns[:, :360]
        data, y = lines.lines(side, json.loads(path.read_bytes()))
        assert all(np.array_equal(a, b) for a, b in zip(g.data, data, strict=True))
        x = y.reshape(-1, 2)
        result[side] = []
        for j, weights in enumerate(WEIGHTS[side]):
            w, prices, prefix = midpoint(g, v, j)
            h = sum(q * a for q, a in zip(weights, prices, strict=True)) / sum(weights)
            lower = compression(w, h, PENALTY[side])
            value, columns = eigh(lower, subset_by_index=(0, 0))
            floor = int(np.floor(value[0] * 1000 - 0.2))
            paid.check_lower(csr_matrix(lower), floor / 1000 + 0.00015)
            free = paid.digits(
                np.sum(abs(v.T @ (x @ paid.f.cuts.s.probes())) ** 2, axis=0)
            )
            row = dict(weights=weights, lower_milli=floor, free=free)
            if (side, j) in (("N", 3), ("P", 0)):
                row["challenge"] = example(g, v, w, prices, h, columns[:, 0], prefix, j)
            result[side].append(row)
            x = g.layer(paid.f.LAYERS[j]) @ x
    return result


if __name__ == "__main__":
    OUT.write_text(json.dumps(run(), indent=2) + "\n")
