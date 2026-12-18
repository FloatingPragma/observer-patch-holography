"""Unfold the linear frequencies before taking Wick products. No simulator imports."""

import argparse
from hashlib import sha256
import json
from math import comb
from pathlib import Path

import numpy as np

if __package__:
    from . import witness_reader as reader
else:
    import witness_reader as reader

ROOT = Path(__file__).parent
DATA = ROOT / "band_data"
WINDOWS = (8, 16, 32)


def small():
    first = [reader.load(reader.FOLDER / f"{t}.npz") for t in (1, 2)]
    T, h, _, links, _ = reader.estimate(first)
    if first[0]["sha"] != first[1]["sha"]:
        raise ValueError("mixed training preparations")
    check = reader.check_homes(reader.FOLDER, first[0]["sha"], links)
    L = np.zeros_like(T)
    for i, j in links:
        L[i, j] = L[j, i] = -1
    L -= np.diag(L.sum(1))
    # Constrain the uniform direction to zero and impose a common link weight.
    scale = np.sum(L * (2 * np.eye(len(L)) - T)) / np.sum(L * L)

    def limits(step):
        # Drop the largest eigenvalue (candidate constant shift).
        angles = np.arccos(np.linalg.eigvalsh(step)[:-1] / 2)
        lo, hi = angles.min(), angles.max()
        return dict(
            alpha=[float(2 * lo), float(2 * hi)],
            beta=[float(4 * lo), float(4 * hi)],
            gap=float(4 * lo - 2 * hi),
        )

    return dict(
        check=check,
        first_response=h,
        link_weight=float(scale),
        unconstrained=limits(T),
        equal_links=limits(2 * np.eye(len(L)) - scale * L),
    )


def _orbits(faces, degree):
    """Compress only by verified graph symmetries, including the corner weights."""
    adj = {}
    for i, j, k in faces:
        for a, b, c in ((i, j, k), (j, k, i), (k, i, j)):
            adj.setdefault((a, b), set()).add(c)
            adj.setdefault((b, a), set()).add(c)
    # A triangle starting at an exceptional vertex fixes each symmetry.
    roots = [(a, b, c) for (a, b), v in adj.items() if degree[a] == 5 for c in v]
    x, y, z = roots[0]
    label = np.arange(len(degree))
    for u, v, w in roots:
        perm = {x: u, y: v, z: w}
        todo = [(x, y), (y, z), (z, x)]
        while todo:
            i, j = todo.pop()
            for k in adj[i, j]:
                if k not in perm:
                    (other,) = adj[i, j] - {k}
                    (target,) = adj[perm[i], perm[j]] - {perm[other]}
                    perm[k] = target
                    todo.extend([(i, k), (k, j)])
        if len(set(perm.values())) != len(degree) or any(
            (perm[i], perm[j]) not in adj for i, j in adj
        ):
            raise ValueError("invalid graph symmetry")
        label = np.minimum(label, [perm[i] for i in range(len(label))])
    return np.unique(label, return_counts=True)


def basis(log):
    faces = log["faces"]
    tri = np.asarray(faces)
    degree = np.bincount(tri.ravel())
    area = degree / 6
    i, j = tri.ravel(), np.roll(tri, -1, axis=1).ravel()
    edges = np.unique(np.sort(np.column_stack([i, j]), axis=1), axis=0)
    B = np.zeros((len(edges), len(area)))
    B[np.arange(len(edges)), edges[:, 0]] = 1
    B[np.arange(len(edges)), edges[:, 1]] = -1
    B /= np.sqrt(area)
    eig, V = np.linalg.eigh(B.T @ B)
    k, F = eig[1:], V[:, 1:] / np.sqrt(area[:, None])
    group = np.r_[0, 1 + np.flatnonzero(np.diff(k) > 1e-8)]
    sizes = np.diff(np.r_[group, len(k)])
    np.testing.assert_allclose(np.repeat(k[group], sizes), k, atol=1e-10, rtol=0)
    if sizes[0] != 3:
        raise ValueError("unexpected multiplicity")
    ix, counts = _orbits(faces, degree)
    # P_s(i,j) = sum over modes in shell s of F_ia F_ja.
    U = np.add.reduceat(F[ix, :, None] * F.T[None, :, :], group, axis=1)
    P = np.stack([np.full_like(U[:, 0], 1 / area.sum()), U[:, 0] / sizes[0]])
    P *= counts[:, None] * area[ix, None] * area[None, :]
    return (
        k,
        group,
        sizes,
        U.transpose(1, 0, 2).reshape(len(group), -1),
        P.reshape(2, -1),
    )


def windows(theta, p2, U, P):
    E = theta[:, None] + theta[None, :]
    overlap = (P[:, None] * U[None]) @ U.T
    target = 4 * overlap * (E**2 - p2[:, None, None])
    weighted = np.array([target * np.cos(E / 3) ** (2 * m) for m in WINDOWS])
    # Exact trigonometric polynomial on summed frequencies, without FFT bins.
    t = np.arange(max(WINDOWS) + 1)
    weights = np.array(
        [
            [
                comb(2 * m, m - i) * (1 if i == 0 else 2) / 4**m if i <= m else 0
                for i in t
            ]
            for m in WINDOWS
        ]
    )
    phase = np.exp(2j / 3 * t[:, None] * theta)
    # Synthetic narrow lines check the filter on folded and unfolded lines.
    for i in [0, len(theta) - 1]:
        direct = [np.cos(4 * theta[i] / 3) ** (2 * m) for m in WINDOWS]
        np.testing.assert_allclose(
            weights @ (phase[:, i] ** 4).real, direct, atol=1e-13
        )

    def compare(groups):
        pred = np.einsum("abij,i,j->ab", weighted, groups[0], groups[1])
        rows = (groups[2:, None, :] * phase).reshape(-1, len(theta)) @ U
        beta = (
            128
            * np.pi**2
            * weights
            @ np.prod(rows.reshape(4, len(t), -1), axis=0).real
            @ P.T
        )
        return np.stack([pred, beta, beta - pred, beta / pred])

    def positive_control(groups):
        # Supply a normal derivative covariance from two time derivatives of
        # the measured square channel. Compare to the independent energy sum.
        def lines(n):
            return (groups[:2, None, :] * phase * theta**n) @ U

        x, y = lines(0)
        dx, dy = lines(1)
        ddx, ddy = lines(2)
        alpha = 4 * weights @ (x * y).real @ P.T
        e2 = 4 * weights @ (ddx * y + 2 * dx * dy + x * ddy).real @ P.T
        return e2 - alpha * p2

    return compare, positive_control


def _measure(packet, k):
    """Moment estimates for dephased, positive-frequency linear readings."""
    h = float(packet["h"])
    lag = packet["lag"]
    theta = 2 * np.arcsin(h * np.sqrt(k) / 2)
    np.testing.assert_array_equal(lag, np.where(theta < np.pi / 16, 8, 2))
    omega = np.sin(theta) / h
    c, s = np.cos(theta * lag), np.sin(theta * lag)
    H = s / omega
    early, J, late, mx, mp = packet["observed"].astype(float).transpose(2, 0, 1)
    Y, R = early - mx, late - c * mx - H * mp
    Z = R - H * J
    xx = Y**2 - 0.5
    pp_scaled = ((Z - c * Y) ** 2 - (c**2 + H**2) / 2) / s**2
    comm = R * J / s
    scale = np.sqrt(3) * h / 4
    estimates = scale * (xx + pp_scaled + comm)
    mute = scale * (xx + pp_scaled)
    controls = {}
    for t in (2, 8):
        take = lag == t
        x = R[:, take]
        j = J[:, take]
        v = H[take]

        def response(signed):
            r = (x * signed) @ v / (v @ v)
            return [float(r.mean()), float(r.std(ddof=1) / np.sqrt(len(r)))]

        controls[str(t)] = dict(
            modes=int(take.sum()),
            signed=response(j),
            wrong_trial=response(np.roll(j, 1, axis=0)),
        )
    quiet = h * np.sqrt(3) / (2 * omega)
    return theta, estimates, mute, quiet, controls


def run():
    folder = ROOT / "records" / "3"
    log = json.loads((folder / "home.json").read_text())
    with np.load(DATA / "probes.npz", allow_pickle=False) as stored:
        packet = dict(stored)
    if (
        packet["home_sha"].item() != log["records_sha256"]
        or packet["meter_sha"].item()
        != sha256((folder / "meter.npz").read_bytes()).hexdigest()
    ):
        raise ValueError("wrong preparation")
    for lag in (2, 8):
        stamps = [packet[f"t{lag}_{key}"] for key in ("home_writes", "early", "late")]
        np.testing.assert_array_equal(
            stamps[0], np.tile(np.arange(1, 449 + lag)[:, None], (1, 1280))
        )
        np.testing.assert_array_equal(stamps[1], stamps[0][447])
        np.testing.assert_array_equal(stamps[2], stamps[0][-1])
    k, group, sizes, U, P = basis(log)
    np.testing.assert_allclose(k, packet["k"], atol=1e-10, rtol=0)
    theta, records, mute, quiet, control = _measure(packet, k)
    p2 = np.array([0, float(packet["h"]) ** 2 * k[0]])
    compare, positive_control = windows(theta[group], p2, U, P)

    def grouped(x):
        return np.add.reduceat(x, group, axis=1) / sizes

    trial = grouped(records).reshape(6, 16, 4, len(group)).mean(2)
    mean = trial.mean(1)
    full = compare(mean)
    positive_error = float(np.max(np.abs(positive_control(mean) - full[0])))
    if positive_error > 1e-10:
        raise ArithmeticError("translation control failed")
    changes = np.stack([compare((16 * mean - trial[:, i]) / 15) for i in range(16)])
    se = np.sqrt(15) * changes.std(axis=0)
    spread = full[3, 0] - full[3, -1]
    spread_se = np.sqrt(15) * (changes[:, 3, 0] - changes[:, 3, -1]).std(0)
    muted = compare(grouped(mute).reshape(6, 64, -1).mean(1))
    ideal = compare(np.tile(quiet[group], (6, 1)))

    def table(x):
        return {
            name: x[i].tolist()
            for i, name in enumerate(
                ("translated_alpha", "held_beta", "difference", "ratio")
            )
        }

    return dict(
        witness=small(),
        source=log["records_sha256"],
        trials_per_lag=len(records),
        forecast_check=float(packet["meter_forecast_error"]),
        probes_sha256=sha256((DATA / "probes.npz").read_bytes()).hexdigest(),
        linear_positive_support=[float(theta.min()), float(theta.max())],
        spatial_p2=p2.tolist(),
        window_m=list(WINDOWS),
        signed_controls=control,
        readings=table(full),
        jackknife_se=table(se),
        common_gain_check=dict(
            broad_minus_narrow=spread.tolist(), paired_se=spread_se.tolist()
        ),
        translation_positive_control_max_error=positive_error,
        muted=table(muted),
        quiet_diagnostic=table(ideal),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = run()
    dest = DATA / "comparison.json"
    if parser.parse_args().write:
        dest.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        old = json.loads(dest.read_text())
        for panel in ("readings", "jackknife_se", "muted", "quiet_diagnostic"):
            for name, x in result[panel].items():
                np.testing.assert_allclose(x, old[panel][name], atol=1e-10)
        if result["probes_sha256"] != old["probes_sha256"]:
            raise ValueError("different probes")
    print(json.dumps(result, allow_nan=False))
