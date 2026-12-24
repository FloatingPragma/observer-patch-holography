"""Information of the last three local settings in a tip's measured seal sign."""

from itertools import product
import json

import numpy as np

from ...chime import ports
from . import hands, records

SIGNS = np.array(list(product([-1, 1], repeat=3)))


def context(row, spindle=True):
    v = np.array(row["vector"]) @ [1, 1j]
    bra = hands.detector(np.array([row["home"]]), np.array([row["delay"]]), spindle)[0]
    return v, bra, np.array(row["ports"]), np.abs(row["angles"])


def jets(data):
    v, bra, k, x = data
    phase = np.exp(1j * SIGNS * x)[..., None, None]
    u = phase * ports.P[k]
    w = phase.conj() * ports.Q[k]
    gate = np.eye(5) - ports.P[k] - ports.Q[k] + u + w
    dgate = 1j * SIGNS[..., None, None] * (u - w)
    ddgate = -u - w
    dv = np.zeros((len(SIGNS), 3, 5), complex)
    ddv = np.zeros((len(SIGNS), 3, 3, 5), complex)
    v = np.tile(v, (len(SIGNS), 1))
    for j in range(3):
        U, d, dd = gate[:, j], dgate[:, j], ddgate[:, j]
        ddv = np.einsum("nab,nijb->nija", U, ddv)
        cross = np.einsum("nab,nib->nia", d, dv)
        ddv[:, j] += cross
        ddv[:, :, j] += cross
        ddv[:, j, j] += np.einsum("nab,nb->na", dd, v)
        dv = np.einsum("nab,nib->nia", U, dv)
        dv[:, j] += np.einsum("nab,nb->na", d, v)
        v = np.einsum("nab,nb->na", U, v)
    a, da, dda = v @ bra, dv @ bra, ddv @ bra
    p = abs(a) ** 2
    d = 2 * (a[:, None].conj() * da).real
    dd = (
        2
        * (a[:, None, None].conj() * dda + da[:, :, None].conj() * da[:, None, :]).real
    )
    if not np.all((p > 0) & (p < 1)):
        raise ArithmeticError("singular detector")
    s = np.sqrt(p * (1 - p))
    J = d / s[:, None]
    H = (
        dd / s[:, None, None]
        + ((p - 0.5) / s)[:, None, None] * J[:, :, None] * J[:, None, :]
    )
    return p, J, H


def contractions(J, H, mask, q):
    """Gauss equation and derivative. The Fisher convention is per offered trial."""
    W = np.diag(np.where(mask, q, 1.0) / 8)
    dW = np.diag(mask.astype(float) / 8)
    g = J.T @ W @ J
    eigen = np.linalg.eigvalsh(g)
    if eigen[0] <= 0:
        raise ArithmeticError("singular information")
    dg = J.T @ dW @ J
    h = np.linalg.inv(g)
    dh = -h @ dg @ h
    Q = np.eye(len(J)) - J @ h @ J.T @ W
    N = W @ Q
    dN = Q.T @ dW @ Q

    def scalar(Z, a, b):
        T = H @ a
        U = H @ b
        trace = np.trace(T, axis1=1, axis2=2) @ Z @ np.trace(U, axis1=1, axis2=2)
        return trace - np.einsum("ij,iab,jba->", Z, T, U)

    return dict(
        metric=g.tolist(),
        eigen=eigen.tolist(),
        det=float(np.linalg.det(g)),
        angular_rank=int(np.linalg.matrix_rank(dg)),
        R=float(scalar(N, h, h)),
        slope=float(scalar(dN, h, h) + 2 * scalar(N, dh, h)),
        fixed_chart_log_volume=float(np.trace(h @ dg) / 2),
    )


def read(row, spindle=True):
    data = context(row, spindle)
    p, J, H = jets(data)
    match = np.flatnonzero((np.sign(row["angles"]) == SIGNS).all(axis=1))
    np.testing.assert_allclose(p[match], row["after_carry"], atol=2e-12, rtol=0)
    mask = (SIGNS[:, 2] > 0) != row["stake"]
    if mask[match].item() != row["vulnerable"]:
        raise ArithmeticError("conditional trigger")
    return dict(
        reference=contractions(J, H, mask, 0.5),
        observed=contractions(J, H, mask, row["quiet_chance"]),
    )


def run():
    archive = json.loads((records.HERE / "records.json").read_bytes())
    result = {}
    for name in ("cases", "control"):
        rows = {
            key: read(item["tip"], name == "cases")
            for key, item in archive[name].items()
            if "tip" in item
        }
        s = np.array([row["reference"]["slope"] for row in rows.values()])
        print(name, len(rows), "negative", np.sum(s < 0), "positive", np.sum(s > 0))
        result[name] = rows
    return result


if __name__ == "__main__":
    (records.HERE / "geometry.json").write_text(
        json.dumps(run(), indent=1, allow_nan=False) + "\n"
    )
