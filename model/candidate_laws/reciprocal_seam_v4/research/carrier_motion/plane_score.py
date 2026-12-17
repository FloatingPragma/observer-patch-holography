"""Compare only after freezing the two independently reconstructed charts."""

import json

import numpy as np
from scipy.spatial.distance import pdist

from .outer_check import read
from .registration import HERE, digest


def overlap(a, b):
    return np.all((a[..., 0] <= b[..., 1]) & (b[..., 0] <= a[..., 1]))


def locations(home, key):
    return np.asarray([[c[key] for c in t["path"]] for t in home["records"]])


def check_signs(h, data, fit, late):
    lab = fit["homes"][h]
    pred = locations(lab, "signs")
    actual = np.array(late["calculated"][h], float) / data["digits"]
    assert pred.shape == (*actual.shape, 2)
    # Test also against the exact rounded integer, so display conversion
    # to binary floating point cannot supply a spurious success.
    integers = np.array(late["calculated"][h], object).ravel()
    for (lo, hi), z in zip(pred.reshape(-1, 2), integers, strict=True):
        a, b = float(lo).as_integer_ratio()
        c, d = float(hi).as_integer_ratio()
        assert (
            2 * a * data["digits"] <= (2 * z + 1) * b
            and (2 * z - 1) * d <= 2 * c * data["digits"]
        )
    mask = np.ones(actual.shape[1:4], bool)
    mask[0, :4, 0] = False
    mask[0, 0, 1] = False
    gap = abs(pred.mean(axis=-1) - actual) * np.array(data["scale"])[:, None]
    # Reversing the normal leaves the entire measured square trace unchanged.
    # What happens to the withheld fourth-power responses?
    tol = 40 / data["digits"]
    flipped = -actual[:, :, :, 1, :]
    fails = (
        (flipped + tol < pred[:, :, :, 1, :, 0])
        | (flipped - tol > pred[:, :, :, 1, :, 1])
    ).any(axis=-1)
    fails[:, 0, 0] = False
    return {
        "held_complex": int(mask.sum() * len(actual)),
        "max_scaled_midpoint_error": float(gap[:, mask].max()),
        "normal_reversal_rejected": int(fails.any(axis=(1, 2)).sum()),
        "normal_reversal_spared": np.flatnonzero(~fails.any(axis=(1, 2))).tolist(),
    }


def main_grid(lab):
    grid = lab["records"][17:]
    assert len(grid) == 125
    t = np.asarray([q["path"][0]["position"] for q in grid])
    m = t.mean(axis=-1)
    radius = np.linalg.norm(t[:, :, 1] - t[:, :, 0], axis=1).max() / 2
    assert radius < 1e-5
    separation = pdist(m).min() - 2 * radius
    var = max(q["path"][0]["variance_max"] for q in grid)
    # Centre balls on recovered coordinates, with a margin for the entire
    # interval and a further allowance for the discrete evolution.
    outside = var / (0.99 - radius) ** 2
    assert separation > 1.9995 and outside < 0.0095
    # 5 depths and 25 vertical families. Every depth is observed every time.
    levels = np.unique(np.round(m[:, 2], 3))
    assert len(levels) == 5
    sorted_xy = []
    for z in levels:
        layer = m[np.round(m[:, 2], 3) == z, :2]
        assert len(layer) == 25
        sorted_xy.append(np.array(sorted(map(tuple, np.round(layer, 4)))))
    assert np.max(abs(np.subtract(sorted_xy, sorted_xy[0]))) < 0.0002
    best = np.ptp(m, axis=0)
    return {
        "separation": separation,
        "variance": var,
        "radius": radius,
        "centres": len(m),
        "levels": levels.tolist(),
        "span": best.tolist(),
        "outside": outside,
    }


def make():
    data, fit, late = map(read, ["plane_source", "plane_motion", "plane_later"])
    assert late["forecast"] == digest(HERE / "plane_motion.json")
    assert late["input"] == fit["input"] == digest(HERE / "plane_source.json")
    tests = {}
    p, w = fit["homes"].values()
    for h, lab in fit["homes"].items():
        marks = late["marks"][h]
        assert all(
            mark - lab["reference_mark"] == k * data["homes"][h]["pilots"]["lag"]
            for k, mark in zip(late["waits"], marks, strict=True)
        )
        launch = np.asarray([q["initial"][2] for q in lab["records"]])
        assert (launch[:, 0] <= 0).all() and (launch[:, 1] >= 0).all()
        tests[h] = {
            "predictions": check_signs(h, data, fit, late),
            "cube": main_grid(lab),
            "launch_depth": np.max(abs(launch)),
        }
    a, b = [locations(l, "position") for l in (p, w)]
    assert overlap(a, b)
    v, u = [np.asarray([q["velocity"] for q in l["records"]]) for l in (p, w)]
    assert overlap(v, u)

    # All pair distances at each cut. For each home enclose the lengths
    # by the sum of the two Euclidean interval radii.
    def ranges(x):
        result = []
        for cut in x.transpose(1, 0, 2, 3):
            y = cut.mean(axis=-1)
            error = np.linalg.norm(cut[:, :, 1] - cut[:, :, 0], axis=1) / 2
            i, j = np.triu_indices(len(y), 1)
            result.append(np.array([pdist(y), error[i] + error[j]]))
        return np.asarray(result)

    l, r = ranges(a), ranges(b)
    diff = abs(l[:, 0] - r[:, 0])
    assert (diff <= l[:, 1] + r[:, 1]).all()
    # Hold out the vertical orientation of all other launches.
    wrong = b.copy()
    wrong[:, :, 2] = -b[:, :, 2, ::-1]
    bad = (a[..., 0] > wrong[..., 1]) | (wrong[..., 0] > a[..., 1])
    return {
        "forecast": late["forecast"],
        "direct": digest(HERE / "plane_later.json"),
        "checks": tests,
        "centres": int(len(v) * 4),
        "position_gap": np.linalg.norm(
            a.mean(axis=-1) - b.mean(axis=-1), axis=-1
        ).max(),
        "velocity_gap": np.linalg.norm(
            v.mean(axis=-1) - u.mean(axis=-1), axis=-1
        ).max(),
        "ranges": int(diff.size),
        "distance_gap": diff.max(),
        "range_error": max(l[:, 1].max(), r[:, 1].max()),
        "unregistered_normal": int(bad[1:].any(axis=(1, 2)).sum()),
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
