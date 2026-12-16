"""Recover two independent charts from four rows each, then test the reserved pairs."""

import argparse
import json
from itertools import combinations
from math import pi
from pathlib import Path

import numpy as np

from ..small.panels import CAMPAIGN, DEFAULT, load

HERE = Path(__file__).resolve().parent
H = np.array([[1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]], dtype=np.int64)
FAMILY = (0, 0.25, 0.5, 0.75, 1)


def select(d):
    sizes = (d >= 0).sum(axis=1)
    first = int(sizes.argmax())
    component = np.flatnonzero(d[first] >= 0)
    chosen = [first]
    near = d[first].copy()
    while len(chosen) < 16:
        j = int(near.argmax())
        assert near[j] > 0
        chosen.append(j)
        near = np.minimum(near, d[j])
    pool = sorted(chosen)

    def key(p):
        pairs = [d[i, j] for i, j in combinations(p, 2)]
        return -min(pairs), max(pairs), p

    a = min(combinations(pool, 4), key=key)
    b = min(combinations(sorted(set(pool) - set(a)), 4), key=key)
    hold = np.setdiff1d(component, pool)
    return chosen, [list(a), list(b)], hold


def determinant(m):
    a, b, c = map(int, m[0])
    d, e, f = map(int, m[1])
    g, h, i = map(int, m[2])
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def contrast(readings):
    q = H @ readings
    n = q.shape[1]
    col = q.sum(axis=1)
    scatter = n * (q @ q.T) - np.outer(col, col)
    assert (n * int(np.max(np.abs(q)))) ** 2 < 2**62
    singular = np.sqrt(np.maximum(np.linalg.eigvalsh(scatter), 0)) / (2 * n)
    # Exact certificate for a lower bound on the perturbation radius.
    lo, hi = 0, 1 << 20
    s = scatter.astype(object) * 100**2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        m = s - np.eye(3, dtype=object) * (4 * n * mid) ** 2
        if m[0, 0] > 0 and m[0, 0] * m[1, 1] > m[0, 1] ** 2 and determinant(m) > 0:
            lo = mid
        else:
            hi = mid
    return {
        "n": n,
        "distinct": len(np.unique(q.T, axis=0)),
        "scatter": scatter.tolist(),
        "determinant": determinant(scatter),
        "rms_axes": singular.tolist(),
        "error_each_entry": lo / 100,
    }


def root(D):
    # Bracket a rank-three cosine Gram matrix at positive curvature.
    lo = 0.01 / np.max(D)
    hi = pi / np.max(D)

    def last(t):
        return np.linalg.eigvalsh(np.cos(t * D))[0]

    if not (last(lo) > 0 and last(hi) < 0):
        return None
    for _ in range(48):
        m = (lo + hi) / 2
        if last(m) > 0:
            lo = m
        else:
            hi = m
    return (lo + hi) / 2


def chart(D, ranges, omega):
    D = np.asarray(D, dtype=float)
    ranges = np.asarray(ranges, dtype=float)
    if omega == 0:
        J = np.eye(4) - np.ones((4, 4)) / 4
        gram = -0.5 * J @ (D**2) @ J
        cross = -0.5 * J @ (ranges**2 - np.diag(gram)[:, None])
        rank = 3
    else:
        frequency, rank = omega
        gram = np.cos(frequency * D)
        cross = np.cos(frequency * ranges)
    eigen, u = np.linalg.eigh(gram)
    eig = eigen[-rank:]
    if eig[0] <= 0:
        return None
    basis = u[:, -rank:]
    anchors = basis * np.sqrt(eig)
    points = cross.T @ (basis / np.sqrt(eig))
    extra = {}
    if omega != 0:
        norms = np.linalg.norm(points, axis=1)
        if np.any(norms <= 1e-12):
            return None
        points /= norms[:, None]
        anchors /= np.linalg.norm(anchors, axis=1)[:, None]
        extra = {
            "mean_radial_error": float(np.mean(abs(norms - 1))),
            "max_radial_error": float(np.max(abs(norms - 1))),
            "past_antipode": int(np.count_nonzero(frequency * ranges > pi)),
        }
    if omega == 0:
        frequency = 0.0
    recalculated = metric(points, anchors, frequency)
    extra.update(
        {
            "gram_eigenvalues": eigen.tolist(),
            "panel_mae": float(abs(recalculated - ranges.T).mean()),
            "frequency": frequency,
            "rank": rank,
        }
    )
    return points, frequency, extra


def metric(x, y, k):
    if k:
        return np.arccos(np.clip(x @ y.T, -1, 1)) / k
    return np.sqrt(
        np.maximum(
            0, (x * x).sum(axis=1)[:, None] + (y * y).sum(axis=1) - 2 * (x @ y.T)
        )
    )


def reconstruct(D, R):
    k = root(D)
    stats = {"six": D.tolist(), "root": k, "models": {}, "contrast": contrast(R)}
    models = {}
    for f in FAMILY:
        if f and k is None:
            stats["models"][str(f)] = "no bracket"
            continue
        trial = chart(D, R, (k * np.sqrt(f), 3 if f == 1 else 4) if f else 0)
        if trial is None:
            stats["models"][str(f)] = "invalid"
            continue
        points, freq, extra = trial
        stats["models"][str(f)] = extra
        models[f] = (points, freq)
    return stats, models


def score(d, hold, teams, scale):
    # Score all unordered withheld pairs, with further bins at one and two local radii.
    names = ("all", "inner", "outer", "far")
    counts = np.zeros(4, np.int64)
    accum = {}
    hist = {}
    centres = np.zeros((2, len(hold)), np.int64)

    def record(k, v, m):
        # absolute error, squared error, at most one mark, at most scale
        sums = accum.setdefault(k, np.zeros((4, 4)))
        absolute = abs(v)
        for j, t in enumerate((absolute, v * v, absolute <= 1, absolute <= scale)):
            h = np.bincount(m, weights=t, minlength=4)
            h[0] = h.sum()
            sums[:, j] += h

    for low in range(0, len(hold), 192):
        high = min(len(hold), low + 192)
        x = slice(low, high)
        y = slice(low + 1, None)
        tri = np.triu_indices(high - low, 0, len(hold) - low - 1)
        actual = d[np.ix_(hold[x], hold[y])][tri].astype(float)
        assert np.all(actual > 0)
        for j, limit in enumerate((scale, 2 * scale)):
            match = actual <= limit
            centres[j, x] += np.bincount(tri[0][match], minlength=high - low)
            centres[j, y] += np.bincount(tri[1][match], minlength=len(hold) - low - 1)
        m = 1 + (actual > scale).astype(int) + (actual > 2 * scale)
        counts += np.bincount(m, minlength=4)
        record("zero", actual, m)
        results = {}
        for name, charts in zip(("a", "b"), teams, strict=True):
            for frac, (p, k) in charts.items():
                pred = metric(p[x], p[y], k)[tri]
                record(f"{name}{frac}", pred - actual, m)
                results[name, frac] = pred
        for frac in teams[0].keys() & teams[1].keys():
            record(f"between{frac}", results["a", frac] - results["b", frac], m)
        for name in ("a", "b"):
            if (name, 1) in results and (name, 0) in results:
                shell = abs(results[name, 1] - actual)
                flat = abs(results[name, 0] - actual)
                wins = hist.setdefault(name, np.zeros(3, np.int64))
                wins += np.bincount(1 + np.sign(flat - shell).astype(int), minlength=3)
    counts[0] = counts.sum()
    assert counts[0] == len(hold) * (len(hold) - 1) // 2
    assert (
        centres[0].sum() == 2 * counts[1] and centres[1].sum() == 2 * counts[1:3].sum()
    )
    rows = {}
    for i, key in enumerate(names):
        n = int(counts[i])
        if not n:
            continue
        rows[key] = {
            "pairs": n,
            "scores": {
                k: [float(a / n), float(np.sqrt(b / n)), int(c), int(s)]
                for k, mat in sorted(accum.items())
                for a, b, c, s in [mat[i]]
            },
        }
    return rows, {k: v.tolist() for k, v in hist.items()}, centres


def density(centres, scale, teams):
    # Aggregate pairs remove empty-ball divisions. Count scale factors separately.
    n, m = map(int, centres.sum(axis=1))
    assert 0 < n <= m
    z = {"flat_area": 4.0, "flat_volume": 8.0}
    for tag, charts in zip(("a", "b"), teams, strict=True):
        for f, (_, k) in charts.items():
            if not f:
                continue
            u = scale * k
            if f == 1:
                ratio = (1 - np.cos(2 * u)) / (1 - np.cos(u))
            else:
                ratio = (4 * u - np.sin(4 * u)) / (2 * u - np.sin(2 * u))
            z[tag + str(f)] = float(ratio)
    nonempty = centres[0] > 0
    return {
        "radius": scale,
        "counts": [n, m],
        "ratio": m / n,
        "empty": int((~nonempty).sum()),
        "ratios_and_required_relative_error": {
            key: [v, abs(m - v * n) / (m + v * n)] for key, v in z.items()
        },
    }


def run(root_path, level):
    info, d, _ = load(root_path, level)
    chosen, pair, hold = select(d)
    diameter = int(d[np.ix_(chosen, chosen)].max())
    scale = max(1, diameter // 8)
    tests = []
    teams = []
    for a in pair:
        D = d[np.ix_(a, a)]
        R = d[np.ix_(a, hold)]
        stats, charts = reconstruct(D, R)
        stats["panel"] = a
        tests.append(stats)
        teams.append(charts)
    scores, wins, centres = score(d, hold, teams, scale)
    return {
        **info,
        "selected": chosen,
        "diameter": diameter,
        "held": len(hold),
        "teams": tests,
        "pairs": scores,
        "wins_flat_tie_surface": wins,
        "volume": density(centres, scale, teams),
    }


def rounded(value):
    if isinstance(value, float):
        return round(value, 10)
    if isinstance(value, dict):
        return {k: rounded(z) for k, z in value.items()}
    if isinstance(value, list):
        return [rounded(z) for z in value]
    return value


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=DEFAULT)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    rows = []
    for j in range(1, 5):
        entry = run(args.root, j)
        print(
            j,
            entry["pairs"]["all"]["pairs"],
            [round(v[0], 3) for v in entry["pairs"]["all"]["scores"].values()],
            entry["volume"]["ratio"],
            flush=True,
        )
        rows.append(entry)
    report = rounded({"campaign_sha256": CAMPAIGN, "levels": rows})
    if args.write:
        (HERE / "results.json").write_text(json.dumps(report, indent=2) + "\n")
    elif report != json.loads((HERE / "results.json").read_text()):
        raise ValueError("changed receipt")


if __name__ == "__main__":
    main()
