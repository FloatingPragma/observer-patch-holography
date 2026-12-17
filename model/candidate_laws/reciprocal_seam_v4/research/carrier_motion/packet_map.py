"""Which coordinates of an unlabelled positive charge can each home recover?

The input of a home is restricted to its own exterior response calibrations,
arm survey, local clocks and unlabelled trials. There is no site or launch
query on any of those trials.
"""

import json
from fractions import Fraction as F
from math import sqrt

import numpy as np
from scipy.linalg import qr

from .outer_check import read
from .outer_echo import DEN, EDGES, EPS, NAMES, SHOTS, SIZE, elapsed, raw_counts
from .registration import HERE, digest

PLAN = HERE / "packet_map.json"
STARS = {"P": "KVW", "V": "PXH", "W": "PZY"}
CHANGE = np.array([[(b == s) - (a == s) for s in NAMES] for a, b in EDGES])
STOPS = [6, 10]


def unit(values):
    return np.array(values, float) / DEN


def inverse(a, y, tol, pilot):
    # Integer response and right side in units 2^-67. Test the
    # rounded left inverse, including uncertainty in each column.
    scale = 10**10
    left = np.rint(np.linalg.pinv(unit(a)) * scale).astype(np.int64).astype(object)
    d = scale * DEN
    n = len(left)
    defect = np.abs(np.eye(n, dtype=int).astype(object) * d - left @ a).sum(axis=1)
    cost = np.abs(left).sum(axis=1)
    bound = F(int(max(defect)), d) + F(pilot * n * int(max(cost)), 10**9 * scale)
    if bound >= 1:
        raise ValueError("Insufficient rank")
    radius = np.array(defect / d + cost * tol / (scale * 10**9), float) + 1e-12
    x = np.array((left @ y) / d, float)
    return x, radius, float(bound)


def select_rows(m, n):
    return [int(i) for i in qr(unit(m).T, pivoting=True)[2][:n]]


def train(home, old):
    park = np.column_stack([raw_counts(old["pilots"][k])[-1] for k in NAMES])
    free = np.column_stack([raw_counts(home["calibration"][k])[-1] for k in NAMES])
    steady = park[:, 1:] - park[:, 0:1]
    released = free[:, 1:] - free[:, 0:1]
    p = select_rows(steady[:SIZE], 5)
    minor = select_rows(steady[p].T, 5)
    _, _, stable = inverse(steady[p][:, minor], np.zeros(5, object), 10, 10)
    silent = np.array(
        [
            [(1 if s in tips else 0) - 3 * (s == q) for s in NAMES]
            for q, tips in STARS.items()
        ]
    )
    assert np.linalg.matrix_rank(silent) == 3
    assert np.max(abs(unit(park @ silent.T))) < 6 * EPS
    # Three directions invisible to every parked exterior comparison.
    # Their moving records choose three further readings.
    t = select_rows(free[:SIZE] @ silent.T, 3)
    u = select_rows(released[:SIZE], 8)
    return {
        "park": park,
        "free": free,
        "first": np.column_stack(
            [raw_counts(home["calibration"][k])[0] for k in NAMES]
        ),
        "parked": p,
        "extra": t,
        "late": u,
        "rank5": stable,
        "silent": silent,
    }


def infer(cal, ob, split=False):
    n = 5 if split else 0
    use = cal["parked"][:n]
    moving = cal["extra"] if split else cal["late"]
    coeff = np.vstack((cal["park"][use], cal["free"][moving]))
    target = np.r_[raw_counts(ob["held"])[use], raw_counts(ob["field"])[-1, moving]]
    # Error is two independent mean allowances by positivity and normalization.
    x, r, b = inverse(coeff[:, 1:] - coeff[:, :1], target - coeff[:, 0], 10, 10)
    mu = np.r_[1 - sum(x), x]
    err = np.r_[sum(r), r]
    assert np.all(mu + err >= 0) and np.all(mu - err <= 1)
    tests = {}
    for table, z in [
        ("first", ob["field"][0]),
        ("free", ob["field"][1]),
        ("park", ob["held"]),
    ]:
        v = unit(cal[table])
        gap = abs(v @ mu - unit(raw_counts(z)))
        margin = abs(v[:, 1:] - v[:, 0:1]) @ r + 2 * EPS
        assert np.all(gap <= margin)
        tests[table] = max(gap)
    return {"weights": mu.tolist(), "error": err.tolist(), "rank": b, "checks": tests}


def displacement_errors(m, words, dates):
    # Combine the signed rows before taking absolute values. Nearby
    # column errors which cancel in displacement need not add twice.
    scale = 10**10
    l = np.rint(np.linalg.pinv(unit(m)) * scale).astype(np.int64).astype(object)
    costs = []
    for n in range(6):
        b = np.zeros((3, 17), dtype=object)
        b[:, 8:16] = ((np.array(dates) <= n)[:, None] * (CHANGE @ words)).T
        row = b @ l
        residual = np.abs(b * (scale * DEN) - row @ m).sum(axis=1)
        width = np.array(
            residual / (scale * DEN) + np.abs(row).sum(axis=1) * 95e-9 / scale, float
        )
        costs.append(float(np.linalg.norm(width) * sqrt(1 + 1 / sqrt(5))) + 1e-12)
    return np.array(costs)


def calibrate(home, old, full, dates, words):
    # Determine every pure-launch history from the moving and parked
    # calibrations, both made on the exterior. Strict time from the original trial.
    h = {s: raw_counts(v) for s, v in old["pilots"].items()}
    seq = np.stack([h[b] - h[a] for a, b in EDGES])
    mat = []
    for n, strict in zip(
        STOPS, [raw_counts(full), raw_counts(old["source"])[2]], strict=True
    ):
        u = seq[np.arange(8), n - np.array(dates)]
        v = seq[np.arange(8), n - np.array(dates) - 1]
        row = np.column_stack([(u - v).T, v.T, strict - h["P"][n - 3]])
        mat.extend(row[:SIZE])
    m = np.stack(mat)
    data = []
    for s in NAMES:
        trial = raw_counts(home["calibration"][s])
        y = trial - h[s][np.subtract(STOPS, 1)]
        data.append(y[:, :SIZE].reshape(-1))
    # For each starting station every used edge first meets an empty
    # opposite side. Sum |J| <= 5g²/3, sum |Q| <= 5, so <= 19 eps.
    x, r, b = inverse(m, np.stack(data).T, 95, 20)
    assert max(abs(x[-1] - 0.5) - r[-1]) <= 0
    q = x[8:16].T
    frames = [np.eye(9)]
    errors = [np.zeros(9)]
    for n in range(1, 6):
        active = np.array(dates) == n
        frames.append(frames[-1] + q[:, active] @ CHANGE[active])
        errors.append(errors[-1] + r[8:16][active] @ abs(CHANGE[active]))
    assert np.min(np.array(frames) + np.array(errors)[:, None, :]) >= 0
    return (
        np.array(frames),
        np.array(errors),
        q,
        r[8:16],
        b,
        displacement_errors(m, words, dates),
    )


def volume(poses, eps):
    # For all perturbed columns, invert on the zero-sum subspace.
    # Headroom to the simplex boundary gives a ball about the uniform mean.
    z = poses - poses.mean(axis=0)
    right = np.linalg.pinv(z.T)
    right -= right.mean(axis=0)
    defect = np.linalg.norm(z.T @ right - np.eye(6), ord=2) + 1e-12
    radius = max(np.linalg.norm(right, axis=1)) + 1e-12
    gain = defect + 3 * eps * np.linalg.norm(right, ord=2)
    if gain >= 1:
        raise ValueError("No certified volume")
    inner = (1 - gain) / (9 * radius) - eps
    return {
        "center": poses.mean(axis=0).tolist(),
        "least": np.linalg.svd(z, compute_uv=False)[-1],
        "residual": gain,
        "peak": radius,
        "ball": inner,
    }


def packet(report, frames, unc, dr, pts, normal, slab, duration):
    mu = np.array(report["weights"])
    r = np.array(report["error"])[1:]
    origin = frames @ pts
    y = mu @ origin
    # Each reference history has the same additive per-site allowance.
    # The exact unknown mixture is positive. Use its unit sum for the first term.
    q = mu @ frames
    pe = unc + np.einsum("tns,n->ts", abs(frames[:, 1:] - frames[:, 0:1]), r)
    err = dr + np.linalg.norm(origin[:, 1:] - origin[:, :1], axis=-1) @ r
    level = q @ slab
    height_error = np.minimum(pe @ slab, err / sqrt((1 - 2 / sqrt(5)) / 3))
    assert np.max(abs(y @ normal - level * sqrt((1 - 2 / sqrt(5)) / 3))) < 1e-10
    velocity = []
    for i, j in [(k, k + 1) for k in range(5)] + [(0, 5)]:
        l, u = np.array(duration) * (j - i)
        d = y[j] - y[i]
        w = (err[i] + err[j]) / l + np.linalg.norm(d) * (1 / l - 1 / u) / 2
        velocity.append(
            {
                "endpoints": [i, j],
                "mean": (d * ((1 / l + 1 / u) / 2)).tolist(),
                "error": w,
            }
        )
    return {
        "prob": q.tolist(),
        "site_error": pe.tolist(),
        "positions": y.tolist(),
        "pos_error": err.tolist(),
        "level": level.tolist(),
        "level_error": height_error.tolist(),
        "velocities": velocity,
    }


def solve(home, old, full, dates, bases, direct):
    cal = train(home, old)
    # Use only this observer's measured direct Gram. Snap only within the
    # verified four-value alphabet. Test against independent stock.
    d = 1 / sqrt(5)
    gram = np.eye(3) - (np.ones((3, 3)) - np.eye(3)) * d
    assert (
        np.max(abs(np.array(direct["home_gram"]) - gram))
        < direct["off_diagonal_radius"]
    )
    assert np.max(abs(np.array(bases["gram"]) - gram)) < bases["gram_error"]
    basis = np.linalg.cholesky(gram)
    words = np.array([bases["words"][s] for s in NAMES])
    frames, unc, q, rad, rank, dr = calibrate(home, old, full, dates, words)
    pts = words @ basis
    n = basis.sum(axis=0)
    n /= np.linalg.norm(n)
    level = words.sum(axis=1)
    assert set(level) == {0, 1}
    assert np.max(abs((cal["silent"] @ pts) @ (np.eye(3) - np.outer(n, n)))) < 1e-12
    contrast = unit(cal["free"] @ cal["silent"].T) / 3
    cert = {
        "parked": cal["parked"],
        "extra": cal["extra"],
        "late": cal["late"],
        "rank5": cal["rank5"],
        "separation": np.max(abs(contrast), axis=0).tolist(),
        "rank17": rank,
        "net": q.tolist(),
        "net_error": rad.tolist(),
        "terminal": frames[-1].tolist(),
        "terminal_error": unc[-1].tolist(),
    }
    eps = dr[-1]
    cert["calibration_error"] = dr.tolist()
    cert["volume"] = volume(np.column_stack([pts, frames[-1] @ pts - pts]), eps)
    packets = []
    for ob in home["trials"]:
        t = elapsed(home["standard"], ob["marks"])
        one = infer(cal, ob, False)
        two = infer(cal, ob, True)
        assert np.all(
            abs(np.subtract(one["weights"], two["weights"]))
            <= np.add(one["error"], two["error"])
        )
        out = packet(one, frames, unc, dr, pts, n, level, t["duration"])
        packets.append({"late": one, "combined": two, "clock": t, **out})
    return {
        "basis": basis.tolist(),
        "normal": n.tolist(),
        "positions": pts.tolist(),
        "certificate": cert,
        "packets": packets,
    }


def make():
    keys = (
        "packet_returns",
        "packet_pilot",
        "outer_returns",
        "outer_echo",
        "local_axes",
        "local_axes.checks",
    )
    source, pilot, prior, order, axes, extra = map(read, keys)
    hashes = {k: digest(HERE / (k + ".json")) for k in keys}
    assert (
        source["pilot"] == pilot["pilot"] == order["input"] == hashes["outer_returns"]
    )
    assert all(
        q["manifest_sha256"] == source["manifest_sha256"]
        for q in (pilot, prior, order, axes, extra)
    )
    assert source["stops"] == STOPS and all(
        t["band"] == 64 and t["shots"] == SHOTS for t in (pilot, source)
    )
    homes = {}
    for h in "PW":
        base = order["surveys"][h][source["trial"]]
        assert base["source_cut"] == 2
        homes[h] = solve(
            source["labs"][h],
            prior["surveys"][h],
            pilot["reports"][h],
            [base["visits"][e] for e in EDGES],
            axes["homes"][h],
            extra["labs"][h]["direct_angles"],
        )
    return {
        "manifest_sha256": source["manifest_sha256"],
        "inputs": hashes,
        "homes": homes,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
