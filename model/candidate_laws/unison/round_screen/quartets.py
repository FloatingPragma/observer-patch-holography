"""Arc 4804. Read the two split quartets from the differential pulse train."""

import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import chi2

from . import angular, bands, radar, receive, series


START = series.OFFSET + series.SEND[0]
TRAIN = 12
OUTPUT = Path(__file__).with_suffix(".json")


def convolution(theta, drive):
    """Half-step rates caused by the measured forces alone."""
    t = np.arange(len(drive))
    lag = t[:, None] - t[None, :]
    return np.tril(np.cos(theta * (lag + 0.5)) / np.cos(theta / 2)) @ drive


def fit(rate, drive, scale, count):
    def loss(theta):
        return float(
            np.linalg.norm(convolution(theta, drive[:count]) - rate[:count]) ** 2
        )

    grid = np.linspace(0, np.pi - 1e-6, 2049)
    best = int(np.argmin([loss(t) for t in grid]))
    if best in (0, len(grid) - 1):
        raise ValueError("unresolved tone")
    theta = minimize_scalar(
        loss,
        bounds=(grid[best - 1], grid[best + 1]),
        method="bounded",
        options={"xatol": 1e-13},
    ).x
    pred = convolution(theta, drive)

    def report(idx):
        x, y = pred[idx], rate[idx]
        return dict(
            relative=float(np.linalg.norm(y - x) / np.linalg.norm(y)),
            gain=float(np.sum(x * y) / np.sum(x * x)),
        )

    out = dict(energy=float(scale * theta), fit=report(slice(count)))
    if count < len(rate):
        out["held"] = report(slice(count, None))
    return out


def recurrence(theta, rate, drive):
    """Whiten the exact forced difference equation, eliminating both initial quadratures."""
    h, s = bands.H, bands.S
    k = (2 * np.sin(theta / 2) / h) ** 2
    T = len(rate)
    eye = np.eye(T)
    H = eye[:-2] + eye[2:] - 2 * np.cos(theta) * eye[1:-1]
    B = np.diff(np.eye(T - 1), axis=0)
    cov = (
        (h * k) ** 2 * s / 2 * np.eye(T - 2)
        + k * s / 2 * (B @ B.T)
        + (H @ H.T) / (2 * s)
    )
    residual = H @ rate - np.diff(drive[1:], axis=0)
    return np.linalg.solve(np.linalg.cholesky(cov), residual)


def scores(rate, drive, launch, scale, nominal, neighbor, ell):
    # Each ray is a fixed direction once the two corner pairs are specified.
    r = launch[3] / np.linalg.norm(launch[3])
    a = launch[0] - r * (r @ launch[0])
    a /= np.linalg.norm(a)
    df = (len(rate) - 2) * rate.shape[1]

    def profile(energy):
        z = recurrence(energy / scale, rate, drive)
        return float(np.sum(z * z))

    def test(energy, forces):
        z = recurrence(energy / scale, rate, forces)
        value = float(np.sum(z * z))
        reply = float(np.linalg.norm(z @ r) ** 2)
        outgoing = float(np.linalg.norm(z @ a) ** 2)
        return dict(
            energy=float(energy),
            chi2=value,
            upper_tail=float(chi2.sf(value, df)),
            reply=reply,
            outgoing_transverse=outgoing,
            complement=value - reply - outgoing,
        )

    best = minimize_scalar(
        profile, bounds=(ell, ell + 1), method="bounded", options={"xatol": 1e-12}
    )
    critical = chi2.ppf(0.95, df)

    def root(e):
        return profile(e) - critical

    interval = None
    if best.fun < critical and min(root(ell), root(ell + 1)) > 0:
        interval = [brentq(root, ell, best.x), brentq(root, best.x, ell + 1)]
    no_send = drive.copy()
    idx = np.arange(5) * 4
    no_send[idx] -= launch[idx]
    return dict(
        df=df,
        minimum_energy=float(best.x),
        minimum_chi2=float(best.fun),
        crossings_95=interval,
        nominal=test(nominal, drive),
        sibling=test(neighbor, drive),
        continuum=test(ell + 0.5, drive),
        reversed=test(nominal, drive - 2 * launch),
        no_outgoing=test(nominal, no_send),
    )


def symmetry(V, rotations, pairs):
    """Check the two chart generators, their commutant and fivefold source orbits."""
    maps = [V.T @ V[p] for p in rotations]
    defects = [
        np.linalg.norm(V[p] - V @ M) for p, M in zip(rotations, maps, strict=True)
    ]
    comm = np.vstack([np.kron(M, np.eye(4)) - np.kron(np.eye(4), M.T) for M in maps])
    sv = np.linalg.svd(comm, compute_uv=False)
    p = rotations[0]
    orbits = []
    for i, j in pairs:
        rows = []
        for _ in range(5):
            rows.append(V[i] - V[j])
            i, j = p[i], p[j]
        orbits.append(np.linalg.svd(rows, compute_uv=False).tolist())
    return dict(
        orbit_singular_values=orbits,
        subspace_error=float(max(defects)),
        commutator_singular_values=sv.tolist(),
    )


def run():
    log, tape, receipts = receive.both("series")
    relay = receive.load("series", radar.B)[2]
    if relay["active_sha256"] != receipts["first"]["active_sha256"]:
        raise ValueError("relay disagrees")
    faces = log["faces"]
    surface = bands.chart(faces)
    system = bands.modes(surface)
    k, V, B = system
    K = B.T @ B
    rotations = [angular.rotation(faces, i) for i in (0, 1)]
    checks = dict(
        rotations=[float(np.max(abs(K[p][:, p] - K))) for p in rotations],
        residual=float(np.linalg.norm(K @ V - V * k)),
        orthogonality=float(np.linalg.norm(V.T @ V - np.eye(len(k)))),
        norm=float(np.linalg.norm(K)),
    )
    _, _, rates, _, forces, pulses = bands.project(log, tape, surface, system)
    pairs = [faces[0][1:], faces[radar.B][:2]]
    shots = tape["rate"][START:, :, 3]
    if len(shots) != 22:
        raise ValueError("wrong pulse window")
    expected = np.zeros_like(shots)
    for offset, (i, j), power in zip(
        (0, 3), pairs, (radar.OUT, radar.BACK), strict=True
    ):
        t = offset + np.arange(5) * 4
        expected[t, i], expected[t, j] = power, -power
    if not np.array_equal(expected, shots):
        raise ValueError("changed signed pulses")
    scale = surface.radius / (bands.H * bands.SPEED)
    rows = []
    for ell in (3, 4):
        end = (ell + 1) ** 2
        g = slice(end - 4, end)
        gap = min(k[g.start] - k[g.start - 1], k[end] - k[end - 1])
        if gap < 1e-6 or np.ptp(k[g]) > 1e-10:
            raise ValueError("unresolved quartet")
        nominal, neighbor = (
            2 * scale * np.arcsin(bands.H * np.sqrt(k[[g.start, g.start - 1]]) / 2)
        )
        rate, drive, launch = [v[START:, g] for v in (rates, forces, pulses)]
        a, b = launch[0], launch[3]
        pred = convolution(nominal / scale, drive)
        Q = np.linalg.qr(np.stack([b, a], axis=1), mode="complete")[0]

        def sectors(x):
            v = np.linalg.norm(x @ Q, axis=0)
            return [float(v[0]), float(v[1]), float(np.linalg.norm(v[2:]))]

        rows.append(
            dict(
                ell=ell,
                neighbor_gap=float(gap),
                clock_projection=float(np.linalg.norm(pulses[series.OFFSET, g])),
                outgoing=float(np.linalg.norm(a)),
                reply=float(np.linalg.norm(b)),
                cosine=float(a @ b / np.linalg.norm(a) / np.linalg.norm(b)),
                pulse_singular_values=np.linalg.svd(launch, compute_uv=False).tolist(),
                symmetry=symmetry(V[:, g], rotations, pairs),
                measured_norms=sectors(rate),
                predicted_norms=sectors(pred),
                residual_norms=sectors(rate - pred),
                nominal_relative=float(
                    np.linalg.norm(rate - pred) / np.linalg.norm(rate)
                ),
                early=fit(rate, drive, scale, TRAIN),
                full=fit(rate, drive, scale, len(rate)),
                residual=scores(rate, drive, launch, scale, nominal, neighbor, ell),
            )
        )
    return dict(
        receipts=dict(**receipts, relay=relay),
        pairs=pairs,
        active_writes=(np.nonzero(np.any(shots, axis=1))[0] + START + 1).tolist(),
        scale=float(scale),
        checks=checks,
        quartets=rows,
    )


if __name__ == "__main__":
    OUTPUT.write_text(json.dumps(run(), indent=2, allow_nan=False) + "\n")
