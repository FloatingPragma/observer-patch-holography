"""Conjugate receivers on the magnetic survey's periodic calibration chart."""

from pathlib import Path
import argparse
import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.dual import (
    records,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region import (
    disks,
)

HERE = Path(__file__).resolve().parent


def plane():
    points, links = records.wiring()
    L = 6 * np.eye(len(points))
    L[np.arange(len(points))[:, None], links] = -1
    lam, U = np.linalg.eigh(L)
    lam, U = lam[1:], U[:, 1:]
    omega = np.sqrt(lam * (1 - lam / 36))
    theta = 2 * np.arcsin(np.sqrt(lam) / 6)
    d = records.bond(0) @ U / np.sqrt(36 * lam * omega)
    P = U * np.sqrt(lam / (36 * omega))
    Q = U / 2 / np.sqrt(lam / (36 * omega))
    xy = (points + records.SIDE // 2) % records.SIDE - records.SIDE // 2
    r2 = np.sum(xy**2, axis=1) + xy.prod(axis=1)
    return P, Q, theta, d, r2


def response(P, Q, theta, d, lags, w):
    Z = np.exp(1j * np.outer(lags, theta)) * d
    A = disks.Q**2 * ((Z.T * w) @ Z)
    # x and p use the same link convention. The constant mode was removed.
    Q = np.linalg.solve(2 * P @ Q.T, Q)
    X = P @ P.T
    Y = Q @ Q.T
    dX = 2 * P @ A.imag @ P.T
    dY = -2 * Q @ A.imag @ Q.T
    # Cholesky normalizes X. Resolve Y in the dual coordinates.
    C = np.linalg.cholesky(X)
    t, basis = np.linalg.eigh(C.T @ Y @ C)
    nu = np.sqrt(t)
    assert nu.min() > 0.5
    S = np.linalg.solve(C.T, basis)
    T = C @ basis
    scans = np.diag(S.T @ dX @ S)
    back = np.diag(T.T @ dY @ T)
    rate = (nu * scans + back / nu) / 2
    gain = np.log1p(1 / (nu - 0.5))
    return dict(
        modes=len(P),
        occupation=(nu - 0.5).tolist(),
        magnetic=scans.sum() / 2,
        conjugate=(back / t).sum() / 2,
        entropy=gain @ rate,
        ceiling=np.linalg.norm(A, ord="nuc"),
    ), (X, Y, dX, dY)


def results():
    P, Q, theta, d, r2 = plane()
    obj = {}
    for k in (1, 9, 334, 392):
        lags = np.arange(k + 1) if k > 9 else np.array([k])
        w = disks.window((k - lags) * disks.C / 64) if k > 9 else np.ones(1)
        obj[str(k)] = {}
        for r in range(3):
            sel = r2 <= r * r
            entry, _ = response(P[sel], Q[sel], theta, d, lags, w)
            obj[str(k)][str(r)] = entry
    return obj


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    obj = results()
    if p.parse_args().verify:
        disks.check(obj, json.loads((HERE / "quadratures.json").read_text()))
        print("Verified canonical mode readings and entropy variations.")
    else:
        print(json.dumps(obj, indent=2, allow_nan=False))
