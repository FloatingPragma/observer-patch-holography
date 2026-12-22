"""Finite Laplace comparison of the two local Wick channels in Unison receipts."""

from pathlib import Path
import json
import numpy as np
from . import covariance, observer, reader
from ..chime_v2.band_reader import basis

HERE = Path(__file__).parent
SCALES = np.array([0.5, 1.0, 2.0, 4.0, 8.0])
H = 1 / 3


def readings(address):
    log, data, _, receipt = observer.receive(address)
    J = reader.verify(log, data)[0]
    inp = reader.basis_inputs(log, data, J)
    k = inp["k"][1:]
    s = inp["s"]
    W, N, w, _ = covariance._instrument(k, H, s)
    starts = np.arange(32, log["passes"] - 7, 8)
    args = k, inp["y"], inp["p"][:, 1:], inp["z"], inp["d"], starts, H
    x0, p0, a, b, c = covariance._prefix(*args, s)
    res = covariance._residual(*args, x0, p0, 1)
    axes = np.einsum("kij,bkj->bki", W, res)
    amplitude = (axes**2).sum(axis=-1) - np.trace(N, axis1=1, axis2=2)
    finite = w * a + b / w
    return log, receipt, k, starts, amplitude, finite


def collect():
    sets = []
    for address in (3, "repeat", "prospective"):
        log, receipt, k, starts, Q, Q0 = readings(address)
        match = observer.receive(address, 1279)[-1]
        if receipt["active_sha256"] != match["active_sha256"]:
            raise ValueError("journals disagree")
        if sets and sets[0][0]["faces"] != log["faces"]:
            raise ValueError("different chart")
        sets.append((log, receipt, k, starts, Q, Q0))
    k1, indices, sizes, U, P = basis(log)
    np.testing.assert_allclose(k, k1, rtol=0, atol=1e-11)
    for j in range(1, 4):
        if j == 1:
            continue
        # Same measure at both ends. Remove the first projector.
        extra = (
            P[0]
            * np.bincount(np.ravel(log["faces"])).sum()
            / 6
            * U[j - 1]
            / sizes[j - 1]
        )
        P = np.vstack((P, extra))
    # Average within equal graph eigenvalues. Retain the actual trigonometric branches.
    plan = []
    for _, rec, _, starts, Q, Q0 in sets:
        plan.append(dict(receipt=rec, first=(starts + 1).tolist(), count=len(starts)))
    return (
        k[indices],
        indices,
        sizes,
        U,
        P,
        plan,
        np.concatenate([t[3] for t in sets]),
        np.concatenate([t[4] for t in sets]),
        np.concatenate([t[5] for t in sets]),
    )


def product4(X):
    """Fourth-order U statistic over independent block estimates, per corner pair."""
    n = len(X)
    if n < 4:
        raise ValueError("four independent blocks required")
    a = X.sum(axis=0)
    b = (X**2).sum(axis=0)
    c = (X**3).sum(axis=0)
    d = (X**4).sum(axis=0)
    return (a**4 - 6 * a * a * b + 3 * b * b + 8 * a * c - 6 * d) / (
        n * (n - 1) * (n - 2) * (n - 3)
    )


def quadratic(A, B):
    n = len(A)
    return (A.sum(axis=0) * B.sum(axis=0) - (A * B).sum(axis=0)) / (n * (n - 1))


def evaluate(A, B, C, D, P, p2):
    aa = 4 * (P @ quadratic(A, A))
    pred = 8 * (P @ (quadratic(C, A) + quadratic(B, B))) - p2 * aa
    direct = 128 * np.pi**2 * (P @ product4(D))
    return np.stack((aa, pred, direct, direct / pred))


def compare(shells, Q, indices, sizes, U, P, starts, errors):
    theta = 2 * np.arcsin(H * np.sqrt(shells) / 2)
    p2 = np.r_[0, H * H * shells[:3]]
    w = np.sqrt(shells * (1 - H * H * shells / 4))
    coeff = (np.add.reduceat(Q, indices, axis=1) / sizes + 1) * (
        np.sqrt(3) * H / (4 * w)
    )
    alpha = (starts // 8 - 4) % 3 == 0
    folds = np.cumsum(alpha) - 1
    rows = []
    for s in SCALES:
        X = coeff * np.exp(-theta * s)
        A = X[alpha] @ U
        B = (X[alpha] * theta) @ U
        C = (X[alpha] * theta**2) @ U
        D = X[~alpha] @ U
        result = evaluate(A, B, C, D, P, p2)
        row = dict(
            s=float(s),
            alpha=result[0].tolist(),
            predicted=result[1].tolist(),
            beta=result[2].tolist(),
            ratio=result[3].tolist(),
        )
        if errors:
            delete = []
            for f in np.unique(folds):
                keep = folds != f
                mask = keep[alpha]
                delete.append(
                    evaluate(A[mask], B[mask], C[mask], D[keep[~alpha]], P, p2)
                )
            delete = np.stack(delete)
            se = delete.std(axis=0) * np.sqrt(len(delete) - 1)
            row.update(
                ratio_se=se[3].tolist(),
                predicted_se=se[1].tolist(),
                beta_se=se[2].tolist(),
            )
        rows.append(row)
    return rows


def run():
    k, index, size, U, P, plan, starts, Q, finite = collect()
    alpha = (starts // 8 - 4) % 3 == 0
    result = dict(
        inputs=plan,
        alpha_blocks=int(alpha.sum()),
        beta_blocks=int((~alpha).sum()),
        p2=np.r_[0, H * H * k[:3]].tolist(),
    )
    for label, amp in [
        ("read", Q),
        ("mixed", finite),
        ("quiet", np.ones_like(Q)),
        ("removed_ordering", Q - 1),
    ]:
        result[label] = compare(k, amp, index, size, U, P, starts, label == "read")
    return result


if __name__ == "__main__":
    r = run()
    (HERE / "spectral.json").write_text(json.dumps(r, indent=2, allow_nan=False) + "\n")
    for name in ("read", "mixed", "quiet", "removed_ordering"):
        print(name)
        for line in r[name]:
            print(
                line["s"],
                np.round(line["ratio"], 3),
                np.round(line.get("ratio_se", []), 3),
            )
