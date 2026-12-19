"""Drive the measured low-mode field forward with the receiver's own transfer record."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import block_diag
from scipy.stats import chi2, norm

from .. import records
from ..cycles import paths, prices
from ..circulation import neighbor, replicate, smooth

HERE = Path(__file__).parent
ALPHA = 0.01 / 138
Z = norm.isf(ALPHA / 2)
RANKS = (3, 8, 15)


def interval(a, b, c):
    """Solve a + b x + c x² ≤ 0 on the whole real line. None is an open end."""
    if c == 0:
        if b == 0:
            return [[None, None]] if a <= 0 else []
        return [[None, -a / b]] if b > 0 else [[-a / b, None]]
    disc = b * b - 4 * a * c
    if disc <= 0:
        if c < 0:
            return [[None, None]]
        return [] if disc < 0 else [[-b / (2 * c)] * 2]
    q = -0.5 * (b + np.copysign(np.sqrt(disc), b))
    lo, hi = sorted((q / c, a / q))
    return [[lo, hi]] if c > 0 else [[None, lo], [hi, None]]


def geometry(info, tape):
    """Actual shared words and four noisy channels. Use the stored ring sense."""
    if "seed" in info:
        raise ValueError("expected sealed survey")
    eig, m, U = smooth.basis(info)
    U = U[:, : max(RANKS)]
    d = np.sqrt(eig[1 : 1 + U.shape[1]])
    mesh, _, _, old, _, after = paths.arrangements(info, tape["lab"])
    kick = prices.kick_matrix(mesh)
    # Orient all faces consistently, using the first arc of each stored ring.
    faces = np.asarray(info["faces"])
    orientation = np.zeros(len(m))
    for corners, e, reverse in mesh.rings:
        a, b = mesh.pair[e[:, 0]].T
        first, nxt = np.where(reverse[:, 0], b, a), np.where(reverse[:, 0], a, b)
        face = faces[first]
        match = np.any(face[:, :, None] == faces[nxt, None, :], axis=2)
        arc = match & np.roll(match, -1, axis=1)
        np.testing.assert_equal(arc.sum(1), np.ones(len(arc)))
        orientation[corners] = np.where(face[arc] == corners, 1, -1)
    C = kick.multiply(orientation * m / 2).tocsr()
    np.testing.assert_allclose(C @ np.ones(len(m)), 0, atol=1e-12)
    P = (C @ U) / d
    np.testing.assert_allclose(P.T @ P, np.eye(len(d)), atol=1e-11)
    R = -(kick.T @ P)
    np.testing.assert_allclose(R, -2 * (orientation / m)[:, None] * U * d, atol=1e-11)
    return kick, P, after - old, R, U, d, m


def projection(info, tape):
    kick, P, f, R, U, d, m = geometry(info, tape)
    hcov = prices.LOOP_VAR * (R.T @ R)
    z = (2 * tape["rate"][:, :, 1] - 3 * tape["rate"][:, :, 3]) / 5
    y = ((tape["lo"] + tape["hi"]) / 2) @ P
    J = f @ P
    H = z @ R
    close = tape["close"] @ P
    slopes = tape["rate"] @ [2 / 15, 0, 3 / 10, 0]
    Q = trailing(slopes, U, m)
    return y, H, J, close, Q, d, hcov


def trailing(slopes, U, m):
    """Use labels t−31 through t only. The unused first 31 rows remain zero."""
    rows = np.cumsum(slopes, axis=0)
    mean = rows[31:].copy()
    mean[1:] -= rows[:-32]
    flat = (U[:, :, None] * U[:, None, :]).reshape(len(m), -1) / m[:, None]
    out = np.zeros((len(rows), U.shape[1], U.shape[1]))
    out[31:] = ((mean / 32) @ flat).reshape(len(mean), U.shape[1], U.shape[1])
    return out


def apply(A, x):
    return (A @ x[..., None])[..., 0]


def force_kernel(q, d):
    return (2 / 3) * q * d[:, None] * d


def propagate(initial, inputs, K):
    """No targets, future meters or selectors in this interface."""
    rank = K.shape[-1]
    identity = np.broadcast_to(np.eye(rank), K.shape)
    A = np.concatenate(
        (
            np.concatenate((identity, identity), axis=2),
            np.concatenate((-K, identity - K), axis=2),
        ),
        axis=1,
    )
    state = initial.copy()
    for j in inputs.transpose(1, 0, 2):
        state = apply(A, state) + np.column_stack((j, -apply(K, j)))
    return state, np.linalg.matrix_power(A, inputs.shape[1])


def statistic(delta, cov):
    white = apply(np.linalg.inv(np.linalg.cholesky(cov)), delta)
    stat = np.sum(white**2)
    return dict(stat=stat, df=delta.size, tail=chi2.sf(stat, delta.size))


def panel(y, H, J, close, q, d, hcov, h):
    rank = len(d)
    start = np.arange(31, len(y) - h, h + 1)
    if not len(start):
        raise ValueError("no complete forecast")
    x = np.column_stack((y, H))
    initial = x[start]
    target = x[start + h]
    inputs = J[start[:, None] + np.arange(h)]
    G = force_kernel(q[start], d)
    R = block_diag(3 * np.eye(rank), hcov)
    # Under balance alone the observed impulses of the intervening
    # writes are used to test the first equation, never to make forecasts.
    raw = H[start[:, None] + np.arange(h)]
    balance = statistic(
        y[start + h] - y[start] - (inputs + raw).sum(1), 6 * np.eye(rank) + h * hcov
    )
    # Construct a direction using a closing selector, not the forecast
    # errors. Set X_t = close_t, H_t = 0 at the first drift only.
    aux = np.column_stack((close[start] - inputs[:, 0], np.zeros_like(H[start])))
    zero = np.zeros_like(G)
    axis = propagate(aux, inputs, G)[0] - propagate(aux, inputs, zero)[0]
    scalar = (np.trace(q[start], axis1=1, axis2=2) / rank)[:, None, None] * np.eye(rank)
    models = {}
    for key, A in [
        ("full", G),
        ("zero", zero),
        ("reverse", -G),
        ("scalar", force_kernel(scalar, d)),
        ("omit", G),
    ]:
        pred, F = propagate(
            initial, inputs if key != "omit" else np.zeros_like(inputs), A
        )
        cov = R + F @ R @ F.swapaxes(1, 2)
        residual = target - pred
        projected = apply(np.linalg.inv(cov), axis)
        precision = np.sum(projected * axis)
        z = np.sum(projected * residual) / np.sqrt(precision)
        models[key] = dict(**statistic(residual, cov), z=z, precision=precision)
    return dict(h=h, starts=(start + 1).tolist(), balance=balance, models=models)


def multiplier(y, H, J, close, q, d, hcov):
    G = force_kernel(q[31:-1], d)
    w = apply(G, close[31:-1])
    B = apply(G.swapaxes(1, 2), w)
    a = np.sum(w * np.diff(H[31:], axis=0))
    b = np.sum(B * (y[31:-1] + H[31:-1] + J[31:-1]))
    left = np.zeros_like(H[31:])
    left[1:] += w
    left[:-1] -= w
    c = np.sum((left @ hcov) * left)
    cross = 2 * np.sum((left[:-1] @ hcov) * B)
    e = np.sum((B @ hcov) * B) + 3 * np.sum(B**2)
    mean = np.array([a, b])
    var = np.array([c, cross, e])
    limits = interval(*(np.convolve(mean, mean) - Z**2 * var))
    return dict(mean=mean.tolist(), variance=var.tolist(), intervals=limits)


def analyze(data):
    y, H, J, close, Q, d, hcov = data
    rows = []
    for r in RANKS:
        args = (
            *(x[:, :r] for x in (y, H, J, close)),
            Q[:, :r, :r],
            d[:r],
            hcov[:r, :r],
        )
        rows.append(
            dict(
                rank=r,
                multiplier=multiplier(*args),
                panels=[panel(*args, h) for h in (1, 16)],
            )
        )
    return rows


def load(root, key):
    if key == "long":
        info, tape, digest = neighbor.delivered(root)
    else:
        for name in ("manifest.json", "receipts.json"):
            if (root / name).read_bytes() != (
                replicate.HERE / "level3_repeat" / name
            ).read_bytes():
                raise ValueError("changed second delivery")
        info, tape, _ = replicate.open_inbox(root, 0)
        digest = records.booking.digest(root / "manifest.json")
    return digest, projection(info, tape)


def run(long_root, short_root):
    result = dict(plan=records.booking.digest(HERE / "PLAN.md"), alpha=ALPHA, cutoff=Z)
    for key, root in (("long", long_root), ("short", short_root)):
        digest, data = load(root, key)
        result[key + "_digest"] = digest
        result[key] = analyze(data)
    return result


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
