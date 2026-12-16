"""Distinguish a common radial measurement from three broad directional contrasts."""

import argparse
import json
from pathlib import Path

import numpy as np

from .ranges import (
    CAMPAIGN,
    DEFAULT,
    HERE,
    H,
    chart,
    load,
    metric,
    root,
    rounded,
    select,
)


def local(d, R, hold, scale):
    # Gram of contrast increments in measured balls. Use each held receiver as centre.
    q = (H @ R).T
    sums = np.stack([q[:, i] * q[:, j] for i in range(3) for j in range(3)], axis=1)
    all_m = np.column_stack((np.ones(len(hold)), q, sums))
    out = []
    for radius in (scale, 2 * scale):
        blocks = []
        for k in range(0, len(hold), 256):
            members = d[np.ix_(hold[k : k + 256], hold)] <= radius
            block = members @ all_m
            n = block[:, 0]
            x = block[:, 1:4]
            M = (
                block[:, 4:].reshape(-1, 3, 3) * n[:, None, None]
                - x[:, None, :] * x[:, :, None]
            )
            singular = np.sqrt(np.maximum(np.linalg.eigvalsh(M), 0)) / (2 * n[:, None])
            blocks.append(singular)
        values = np.vstack(blocks)
        out.append(
            {
                "radius": radius,
                "median_rms": np.median(values, axis=0).tolist(),
                "median_weakest_fraction": float(np.median(values[:, 0]) / radius),
                "robust_one": int((values[:, 0] > 2 + 1e-8).sum()),
                "total": len(hold),
            }
        )
    return out


def align(target, source):
    left, _, right = np.linalg.svd(source.T @ target)
    return left @ right


def variants(x, other, side, k):
    # Only the panel rows enter the change of frame.
    Q = align(x[:8], other[:8])
    other = other @ Q
    rows = x[4 * side : 4 * side + 4]
    normal = np.linalg.solve(rows, np.ones(4))
    height = 1 / np.linalg.norm(normal)
    normal *= height
    assert np.allclose(rows @ normal, height)
    rms = np.sqrt(np.mean(np.sum((other[:8] - x[:8]) ** 2, axis=1)))
    a = x[8:]
    b = other[8:]
    za = a @ normal
    zb = b @ normal
    w = a - za[:, None] * normal
    den = np.linalg.norm(w, axis=1)
    assert den.min() > 1e-8
    z0 = np.full_like(za, height)
    unit = w / den[:, None]

    def rebuild(z):
        return z[:, None] * normal + np.sqrt(np.maximum(0, 1 - z * z))[:, None] * unit

    assert np.allclose(rebuild(za), a)

    def radius(z):
        return np.arccos(np.clip(z, -1, 1)) / k

    ra, rb, r0 = map(radius, (za, zb, z0))
    controls = {
        "own": a,
        "fixed": rebuild(z0),
        "other": rebuild(zb),
        "reverse": rebuild(zb[::-1]),
    }
    return (
        controls,
        unit,
        {
            "common_anchor_radius": float(r0[0]),
            "anchor_rms": float(rms),
            "own_rms_to_shell": float(np.sqrt(np.mean((ra - r0) ** 2))),
            "other_rms_to_own": float(np.sqrt(np.mean((ra - rb) ** 2))),
            "reverse_rms_to_own": float(np.sqrt(np.mean((ra - rb[::-1]) ** 2))),
            "correlation": float(np.corrcoef(ra, rb)[0, 1])
            if min(np.std(ra), np.std(rb)) > 1e-10
            else None,
        },
    )


def compare(d, hold, models, k, scale):
    # Use the same unordered pairs for every ablation.
    err = {key: np.zeros((2, 2)) for key in models}
    for low in range(0, len(hold), 256):
        hi = min(len(hold), low + 256)
        i, j = slice(low, hi), slice(low + 1, None)
        mask = np.triu_indices(hi - low, 0, len(hold) - low - 1)
        truth = d[np.ix_(hold[i], hold[j])][mask]
        local = truth <= 2 * scale
        for key, pts in models.items():
            loss = abs(metric(pts[i], pts[j], k)[mask] - truth)
            err[key] += np.array(
                [[loss.sum(), len(loss)], [loss[local].sum(), local.sum()]]
            )
    return {key: (v[:, 0] / v[:, 1]).tolist() for key, v in err.items()}


def shell_tests(d, hold, models, k, unit):
    # Mean squared error on 1 - cos(k d). Fit one common latitude on every held pair.
    n = len(hold)
    count = n * (n - 1) // 2
    low = np.full(181, 2**62, np.int64)
    high = low.copy()
    loss = {key: 0.0 for key in models}
    aa = ab = bb = ta = tt = 0.0
    for start in range(0, n, 256):
        stop = min(n, start + 256)
        i, j = np.triu_indices(stop - start, 0, n - start - 1)

        def selected(m, start=start, stop=stop, i=i, j=j):
            return (m[start:stop] @ m[start + 1 :].T)[i, j]

        truth = 1 - np.cos(k * d[hold[i + start], hold[j + start + 1]])
        base = 1 - np.clip(selected(unit), -1, 1)
        aa += base @ base
        ab += base @ truth
        bb += truth @ truth
        for key, v in models.items():
            z = 1 - selected(v) - truth
            loss[key] += z @ z
        transfer = 1 - selected(models["other"])
        ta += transfer @ base
        tt += transfer @ transfer
        deg = np.around(np.degrees(np.arccos(1 - base)), 7).astype(np.int64)
        pred = np.rint(
            1000 * np.arccos(np.clip(selected(models["other"]), -1, 1)) / k
        ).astype(np.int64)
        uid = (i + start) * n + (j + start + 1)
        np.minimum.at(low, deg, pred * n * n + uid)
        np.minimum.at(high, deg, -pred * n * n + uid)
    r = min(1, max(0, ab / aa))
    optimum = max(0, bb - 2 * r * ab + r * r * aa)
    loss = {key: float(z / count) for key, z in loss.items()}
    loss["optimal_fixed"] = float(optimum / count)
    assert loss["optimal_fixed"] <= loss["fixed"] + 1e-10

    delta = loss["optimal_fixed"] - loss["other"]
    residual = np.sqrt(max(0, (tt - 2 * r * ta + r * r * aa) / count))
    tolerance = (np.sqrt(residual**2 + delta) - residual) / k if delta > 0 else 0

    def sample(index):
        i, j = divmod(int(index), n)
        rad = float(unit[i] @ unit[j])
        return {
            "keys": [int(hold[i]), int(hold[j])],
            "angle_degrees": float(np.degrees(np.arccos(np.clip(rad, -1, 1)))),
            "predicted": float(
                np.arccos(np.clip(models["other"][i] @ models["other"][j], -1, 1)) / k
            ),
            "observed": int(d[hold[i], hold[j]]),
        }

    # Prefix minimum of the negative predictions picks the highest smaller-angle estimate.
    first = np.minimum.accumulate(high)[:-2]
    second = low[2:]
    candidates = [
        (int(x // (n * n) + y // (n * n)), int(x % (n * n)), int(y % (n * n)))
        for x, y in zip(first, second, strict=True)
        if x < 2**62 and y < 2**62
    ]
    _, u, v = min(candidates)
    return {
        "mse": loss,
        "best_sine_squared": float(r),
        "held_error_sufficient": float(tolerance),
        "challenge": [sample(u), sample(v)],
    }


def run(path, level):
    info, d, _ = load(path, level)
    chosen, pair, hold = select(d)
    scale = max(1, int(d[np.ix_(chosen, chosen)].max()) // 8)
    full = np.r_[pair[0], pair[1], hold]
    teams = [
        {"panel": a, "local": local(d, d[np.ix_(a, hold)], hold, scale)} for a in pair
    ]
    for f in (0.25, 0.5, 0.75):
        trials = []
        for a in pair:
            D = d[np.ix_(a, a)]
            k = root(D) * np.sqrt(f)
            pts, _, _ = chart(D, d[np.ix_(a, full)], (k, 4))
            trials.append((pts, k))
        diagnostics = []
        for side, (x, k) in enumerate(trials):
            models, unit, data = variants(x, trials[1 - side][0], side, k)
            data["mae_all_local"] = compare(d, hold, models, k, scale)
            data.update(shell_tests(d, hold, models, k, unit))
            teams[side][str(f)] = data
            diagnostics.append((models["other"], unit, k))
        for side in (0, 1):
            pts, unit, k = diagnostics[1 - side]
            for reading in teams[side][str(f)]["challenge"]:
                i, j = np.searchsorted(hold, reading["keys"])
                reading["opposite_prediction"] = float(
                    np.arccos(np.clip(pts[i] @ pts[j], -1, 1)) / k
                )
                reading["opposite_angle_degrees"] = float(
                    np.degrees(np.arccos(np.clip(unit[i] @ unit[j], -1, 1)))
                )
    return {**info, "teams": teams}


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=DEFAULT)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    rows = []
    for j in range(1, 5):
        level = run(args.root, j)
        rows.append(level)
        print(j, [t["0.75"]["mse"] for t in level["teams"]], flush=True)
    result = rounded({"campaign_sha256": CAMPAIGN, "levels": rows})
    if args.write:
        (HERE / "transfer.json").write_text(json.dumps(result, indent=2) + "\n")
    elif json.loads((HERE / "transfer.json").read_text()) != result:
        raise ValueError("changed transfer")


if __name__ == "__main__":
    main()
