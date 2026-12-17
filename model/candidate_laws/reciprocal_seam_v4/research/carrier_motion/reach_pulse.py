"""Decode a causal two-arm pulse survey. Only late individual gates train the frame."""

import gzip
import hashlib
import json
import sys
from math import pi

import numpy as np

from . import pair_optics as o

INPUT = o.HERE / "reach_pulses.json.gz"
ERROR = 1e-12


def ranges(readings):
    # Recover each unknown slope from two late exposures. A too-early
    # first window or a silent arm is an inconclusive measurement.
    x, y = np.moveaxis(readings, -1, 0)
    u, v = 24**2, 32**2
    a, b = x * x, y * y
    da, db = (2 * x + ERROR) * ERROR, (2 * y + ERROR) * ERROR
    den = b - a
    if np.min(x) <= ERROR or np.min(den - da - db) <= 0:
        raise ValueError("Missing tail or gain")
    r = u - (v - u) * a / den
    # Fraction difference, using both the measured and exact denominator.
    err = (v - u) * (b * da + a * db) / (den * (den - da - db))
    if np.min(r + err) < 0 or np.max(err) > o.METRIC:
        raise ValueError("Pilot resolution")
    return r, err


def predict(ids, refs, pilots):
    leg, err = ranges(pilots)
    idx = np.array([ids.index(i) for i in refs])
    xyz, fit = o.frame(leg.mean(-1), idx[:4])
    d = xyz - xyz[idx[4]]
    total = 2 * (d * d).sum(-1)
    # Enclose the predicted sum including a possible fourth component.
    e = fit["projection_error"]
    h = fit["orthogonal_allowance"]
    radius = 2 * (4 * e * (np.linalg.norm(d, axis=-1).max() + e) + 4 * h * h)
    fit.update(single_leg_error=float(err.max()), sum_error=float(radius))
    request = np.rint(16 * total).astype(np.int64)
    if np.max(abs(16 * total - request)) + 16 * radius >= 0.5:
        raise ValueError("Ambiguous gate")
    return xyz, idx, total, fit, request


def record():
    from . import reach_pulse_source as src

    tags, arms, settings = src.prepare()
    pilot = src.pilots(arms, settings)
    m = predict(tags["ids"], tags["refs"], pilot / src.DIGITS)[-1]
    late = src.spare(arms, settings, m)
    # Share repeated raw pairs of gains. IDs and the order of the
    # measurements are retained. The spare is absent from the decoder.
    pool, inv = np.unique(pilot.reshape(-1, 2), axis=0, return_inverse=True)
    tags.update(
        pool=pool.tolist(),
        scans=inv.reshape(pilot.shape[:-1]).tolist(),
        requests=m.tolist(),
        spare=late,
    )
    return (json.dumps(tags, separators=(",", ":")) + "\n").encode()


def score(xyz, idx, total, fit, m, settings):
    n = settings["ticks"]
    if settings["requests"] != m.tolist() or settings["offsets"] != [-4, 4, 16, 32]:
        raise ValueError("Wrong gate or clock")
    spare = np.array(settings["spare"])
    tops = spare[:, :2] / n
    intervals = np.stack([((tops - 1 / n) ** 2).sum(-1), (tops**2).sum(-1)])
    eps = fit["sum_error"]
    if np.any(total < intervals[0] - eps) or np.any(total > intervals[1] + eps):
        raise ValueError("First activity")
    s = (m[:, None] + np.array(settings["offsets"])) / 16
    expected = np.maximum(0, s - total[:, None])
    observed = spare[:, 2:6] * (4 / pi / settings["digits"])
    margin = 2 * np.sqrt(2 * np.maximum(0, s)) / n + 2 / n**2
    tol = eps + 2 * ERROR
    if (observed > expected + tol).any() or (observed < expected - margin - tol).any():
        raise ValueError("Causal shape")
    if np.max(abs(spare[:, 6])) or np.min(observed[:, 3]) < 1.9:
        raise ValueError("Leg interchange")
    # The same optical unit is fixed with the diagonal comparisons.
    # Arrival controls are checked against the withheld binned data.
    p = total / 2
    later = tops.max(-1)
    early = tops.min(-1)
    mismatch = (later - 1 / n) ** 2 > p + eps / 2
    mean_failure = ((early + later) / 2) ** 2 < p - eps / 2
    z = xyz[:, 2] - xyz[idx[4], 2]
    plane_failure = p - z * z + eps < intervals[0] / 2
    positive = p > eps
    ratio = (later - 1 / n)[positive] / np.sqrt((p + eps / 2)[positive])
    closest = np.flatnonzero(positive)[ratio.argmax()]
    return {
        "comparisons": len(p),
        "gates": int(observed.size),
        "largest_sum_of_squares": float(max(total)),
        "bin_margin": float(margin.max()),
        "largest_discrepancy": float(abs(observed - expected).max()),
        "minima": observed.min(0).tolist(),
        "maxima": observed.max(0).tolist(),
        "wrong_leg_final_nonzero": int(np.count_nonzero(spare[:, 6])),
        "later_reply_excluded": int(mismatch.sum()),
        "arithmetic_mean_excluded": int(mean_failure.sum()),
        "drop_extent_excluded": int(plane_failure.sum()),
        "wait_ratio_lower_bound": float(max(ratio)),
        "report": settings["ids"][closest],
        "first_bins": spare[closest, :2].tolist(),
        "inferred_squared_range": float(p[closest]),
    }


def ordered(leg, settings):
    # Separate file, sourced from angular positive-frequency integrals.
    # No choice of arm labels is needed for this comparison.
    record = json.loads(o.INPUT.read_bytes())
    for key in ("ids", "refs", "manifest_sha256", "bookings_sha256", "observers"):
        if record[key] != settings[key]:
            raise ValueError("Different survey")
    if record["marks"] != [0, 16, 32] or record["width"] != 16:
        raise ValueError("Different width or clock")
    base = np.array(record["ratios"])[np.array(record["columns"])] / record["digits"]
    have = base[..., ::2] + 1j * base[..., 1::2]
    s = (16 + 1j * np.array([16, 32])) ** 2
    theory = np.prod(np.sqrt((16**2 + leg[..., None]) / (s + leg[..., None])), axis=2)
    residual = np.abs(theory - have[:, :4])
    if residual.max() > 3e-12:
        raise ValueError("Surface calibration")
    # A single raw volume return would have this ratio instead.
    mean = leg.mean(-1)[..., None]
    sharp = (16**2 + mean) / (s + mean)
    # Predict all joint gates on the last column from a single old ratio.
    q, err, _ = o.range2(have[:, 4, 0], 16)
    step = np.maximum(
        0,
        (np.array(settings["requests"])[:, None] + np.array(settings["offsets"])) / 16
        - 2 * q[:, None],
    )
    observed = np.array(settings["spare"])[:, 2:6] * (4 / pi / settings["digits"])
    smax = max(settings["requests"]) / 16 + 2
    n = settings["ticks"]
    bound = 2 * np.sqrt(2 * smax) / n + 2 / n**2
    if np.any(observed > step + 2 * err[:, None] + 2 * ERROR) or np.any(
        observed < step - bound - 2 * err[:, None] - 2 * ERROR
    ):
        raise ValueError("Ordered and retarded disagreement")
    return {
        "record_sha256": o.digest(o.INPUT),
        "predicted_complex_ratios": int(residual.size),
        "max_difference": float(residual.max()),
        "wrong_single_volume_ratio_difference": float(abs(sharp - have[:, :4]).max()),
        "one_old_ratio_to_fifth_sum_error": float(2 * err.max()),
        "predicted_gates": int(step.size),
        "max_gate_discrepancy": float(abs(observed - step).max()),
    }


def run(raw):
    t = json.loads(raw)
    pilots = np.array(t["pool"])[np.array(t["scans"])] / t["digits"]
    xyz, idx, total, fit, m = predict(t["ids"], t["refs"], pilots)
    held = score(xyz, idx, total, fit, m, t)
    electric, parents, source = o.electric(t["ids"])
    assert source["manifest_sha256"] == t["manifest_sha256"]
    alignment = o.align(xyz, electric, idx, parents)
    return {
        **{
            k: t[k]
            for k in (
                "release",
                "run",
                "seed",
                "manifest_sha256",
                "observers",
                "domain",
                "ticks",
            )
        },
        "raw_sha256": hashlib.sha256(raw).hexdigest(),
        "leg_pilot_pairs": int(np.prod(pilots.shape[:-2])),
        "projection": fit,
        "held": held,
        "ordered": ordered(ranges(pilots)[0], t),
        "secants": len(parents),
        "electric": alignment,
    }


if __name__ == "__main__":
    if sys.argv[1:] == ["--record"]:
        INPUT.write_bytes(gzip.compress(record(), mtime=0))
    print(json.dumps(run(gzip.decompress(INPUT.read_bytes())), indent=1))
