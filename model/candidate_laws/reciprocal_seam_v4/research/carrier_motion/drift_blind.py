"""Reconstruct private clocks, an anonymous map and the moving pair from late traces."""

import json
from collections import Counter
from itertools import combinations, permutations
from math import sqrt

import numpy as np

from . import birth_paths as b
from . import drift_taps as t
from .registration import digest

TOL = 1e-13
PAIRS = list(combinations(range(5), 2))
DESIGN = np.eye(5)[np.array(PAIRS)].sum(axis=1)


def quartic(readings):
    # Columns of the exact rational Lagrange inverse in decreasing powers.
    if readings.shape[-1] != 5 or np.min(readings) <= TOL:
        raise ValueError("Missing late tail")
    x = np.array(t.TIMES)
    V = np.empty((5, 5))
    for i in range(5):
        other = np.delete(x, i)
        V[:, i] = np.poly(other) / np.prod(x[i] - other)
    w = readings**-2
    dw = 2 * TOL / (readings - TOL) ** 3 + 5e-14 * w
    c4, c3, c2 = np.moveaxis(w @ V[:3].T, -1, 0)
    e4, e3, e2 = np.moveaxis(dw @ abs(V[:3]).T, -1, 0)
    if (c4 <= e4).any():
        raise ValueError("Leading coefficient")
    q = -c3 / (4 * c4)
    r = c2 / c4
    delay = (e3 / 4 + abs(q) * e4) / (c4 - e4)
    total = 6 * q * q - r
    error = 6 * delay * (2 * abs(q) + delay) + (e2 + abs(r) * e4) / (c4 - e4)
    return q, total, float(delay.max()), float(error.max())


TIME = 5e-10
SUM = 3e-8


def assign(home):
    # First take all distinct returns in the last column, giving each
    # stop the same status. Data at earlier stops stay hidden throughout.
    levels = np.sort(home[:, -1])
    cuts = np.flatnonzero(np.diff(levels) > 2 * SUM) + 1
    groups = np.split(levels, cuts)
    if len(groups) != 10 or max(np.ptp(g) for g in groups) > 2 * SUM:
        raise ValueError("Ten signatures")
    pool = [float((x[0] + x[-1]) / 2) for x in groups]
    # Every pair uses distinct endpoints, one of the five at the receiver.
    # With d0=0 the smallest unassigned sum is the next d_i.
    remaining = pool.copy()
    single = [0.0]
    gaps = []
    while remaining:
        candidate = remaining[0]
        for known in single:
            i = np.flatnonzero(abs(np.array(remaining) - candidate - known) <= 3 * SUM)
            if len(i) != 1:
                raise ValueError("Ambiguous endpoint")
            del remaining[int(i[0])]
        single.append(candidate)
    if len(single) != 5:
        raise ValueError("Number of apertures")
    codes = DESIGN @ single
    gaps = np.diff(np.sort(codes))
    if gaps.min() <= 6 * SUM:
        raise ValueError("Ambiguous sum")
    diff = abs(home[..., None] - codes)
    if diff.min(-1).max() > 3 * SUM:
        raise ValueError("Unseen aperture")
    return np.array(single), diff.argmin(-1), float(gaps.min())


def column(records, tags):
    # All possible pair sums are available from matched last stops.
    sums = np.array(
        [
            (np.min(a) + np.max(a)) / 2
            for i in range(10)
            if (a := records[tags == i]).size
        ]
    )
    if len(sums) != 10:
        raise ValueError("Sparse record")
    d = (sums @ DESIGN - sums.sum() / 4) / 3
    e = 2.2 * SUM
    if abs(records - (DESIGN @ d)[tags]).max() > 2 * e + SUM:
        raise ValueError("Unpaired responses")
    i = int(np.argmin(d))
    if abs(d[i]) > e or np.partition(d, 1)[1] <= e:
        raise ValueError("Unknown receiving station")
    return i, d, e


def local(traces):
    t0, L, dt, ds = quartic(traces[0])
    d, code, margin = assign(L)
    stations = [0]
    D = [d]
    E = [np.full(5, SUM)]
    calibration = []
    for tap in traces[1:]:
        q, l, a, bnd = quartic(tap)
        dt, ds = max(dt, a), max(ds, bnd)
        j, y, e = column(l, code[:, -1])
        if j in stations or y[0] <= e or d[j] <= SUM:
            raise ValueError("Coincident pilots")
        # Reciprocity converts instruments 1 and 2 into home time units.
        z = y * d[j] / y[0]
        r = (e * (abs(z) + d[j]) + SUM * (abs(y) + e)) / (y[0] - e)
        D.append(z)
        E.append(r)
        stations.append(j)
        rate = sqrt(y[0] / d[j])
        lo = sqrt((y[0] - e) / (d[j] + SUM))
        hi = sqrt((y[0] + e) / (d[j] - SUM))
        base = t0[:, -1]
        beta = q[0] - rate * base[0]
        error = 2 * TIME * (1 + hi) + max(rate - lo, hi - rate) * np.ptp(base)
        residual = abs(q - (rate * base + beta)).max()
        if residual > error:
            raise ValueError("Clock not affine")
        calibration.append(
            [int(j), float(rate), float(beta), float(residual), float(error)]
        )
    if dt > TIME or ds > SUM:
        raise ValueError("Pulse precision")
    return {
        "launch": t0,
        "code": code,
        "rows": np.array(D),
        "error": np.array(E),
        "anchors": stations,
        "audit": {
            "anchors": stations,
            "base_squared_ranges": d.tolist(),
            "minimum_separation": margin,
            "launch_error": dt,
            "sum_error": ds,
            "clock_calibration": calibration,
        },
    }


def planar(rows, errors, anchors):
    # Coordinates in the oriented plane of the three listening sites.
    # Propagate absolute interval radii alongside each computed value.
    _, j, k = anchors
    a, b, c = rows
    ea, eb, ec = errors
    u = sqrt(a[j])
    s = ea[j] / (u + sqrt(a[j] - ea[j]))
    x = (a + a[j] - b) / (2 * u)
    ex = (ea + ea[j] + eb + 2 * abs(x) * s) / (2 * (u - s))
    h2 = a[k] - x[k] ** 2
    e2 = ea[k] + (2 * abs(x[k]) + ex[k]) * ex[k]
    if h2 <= e2:
        raise ValueError("Planar anchors unresolved")
    h = sqrt(h2)
    eh = e2 / (h + sqrt(h2 - e2))
    y = (a + a[k] - c - 2 * x * x[k]) / (2 * h)
    ey = (
        ea + ea[k] + ec + 2 * (abs(x) * ex[k] + ex * (abs(x[k]) + ex[k]) + abs(y) * eh)
    ) / (2 * (h - eh))
    points = np.column_stack([x, y])
    # An undetected orthogonal component of an elementary aperture.
    delta = np.hypot(ex, ey) + 1e-12
    f = abs(a - x * x - y * y) + ea + delta * (2 * np.hypot(x, y) + delta)
    return points, delta, f


def places(P):
    left, right = P[np.array(PAIRS)].transpose(1, 0, 2)
    return np.column_stack(
        [(left + right) / 2, np.linalg.norm(left - right, axis=1) / 2]
    )


def geometry(panel):
    pos, err, f = planar(panel["rows"], panel["error"], panel["anchors"])
    xyz = places(pos)
    # The omitted component contributes quadratically to size. Report
    # the planar inference and its distinct higher-dimensional check.
    projection = sqrt(2) * err.max()
    lower = min(xyz[:, 2]) - err.max()
    radius = projection + f.max() / (2 * lower)
    panel.update(pos=pos, xyz=xyz, radius=float(radius))
    panel["audit"].update(
        plane_position_error=float(projection),
        position_error=float(radius),
        unseen_arm_bound=float(np.sqrt(f).max()),
        least_half_extent=float(min(xyz[:, 2]) - err.max()),
    )
    return panel


def fit_early(panel, early):
    # Predict a local detector event outside the five late samples.
    d = panel["rows"][0]
    legs = d[np.array(PAIRS)[panel["code"]]]
    wait = t.EARLY - panel["launch"]
    diff = wait**2 - legs.max(-1)
    margin = SUM + TIME * (2 * abs(wait) + TIME)
    if (
        (wait <= TIME).any()
        or (abs(diff) <= margin).any()
        or np.any((diff > 0) != early)
    ):
        raise ValueError("Earlier prediction")
    wrong = (wait**2 - legs.mean(-1) > margin) & ~early
    return {
        "predictions": int(early.size),
        "detections": int(early.sum()),
        "min_margin": float((abs(diff) - margin).min()),
        "single_arrival_excluded": int(wrong.sum()),
    }


def panels(data):
    return [
        geometry(local([data[f"t{j + i}"] / t.DIGITS for i in range(3)]))
        for j in (0, 3)
    ]


def match(a, c):
    # A three-edge path fixes all five vertex names by incidence. Use
    # only the shared receipts for these three stops to learn the map.
    index = np.array(
        [
            np.flatnonzero(a["code"][:, -1] == PAIRS.index(ij))[0]
            for ij in [(0, 1), (1, 2), (2, 3)]
        ]
    )
    cross = [DESIGN[k["code"][index, -1]].T.tolist() for k in (a, c)]
    if sorted(cross[0]) != sorted(cross[1]):
        raise ValueError("No incidence map")
    perm = [cross[1].index(k) for k in cross[0]]
    lift = np.array([PAIRS.index(tuple(sorted((perm[i], perm[j])))) for i, j in PAIRS])
    if not np.array_equal(lift[a["code"]], c["code"]):
        raise ValueError("Unmatched stop")
    # Infer scale and origin on two common, widely separated replay
    # launches. The spacing of the stock marks is a separate comparison.
    x, y = a["launch"], c["launch"]
    l, h = np.argmin(x[:, -1]), np.argmax(x[:, -1])
    width = x[h, -1] - x[l, -1]
    rate = (y[h, -1] - y[l, -1]) / width
    delta = 2 * TIME * (1 + abs(rate)) / (width - 2 * TIME)
    shift = y[l, -1] - rate * x[l, -1]
    err = np.max(abs(y - rate * x - shift))
    if rate <= delta or err > 2 * TIME * (1 + rate + delta) + delta * np.ptp(x):
        raise ValueError("Inconsistent clocks")
    return (
        perm,
        lift,
        {
            "receipts": index.tolist(),
            "permutation": perm,
            "clock_rows": [int(l), int(h)],
            "rate": float(rate),
            "rate_error": float(delta),
            "shift": float(shift),
            "max_time_residual": float(err),
        },
    )


def frame(a, c, perm, lift, clocks):
    # Aim the second baseline along the first panel's 0-1 and orient
    # the normal in that plane by label 2. Keep the positive depth.
    positions = c["pos"][perm]
    u = positions[1] - positions[0]
    u /= np.linalg.norm(u)
    v = np.array([-u[1], u[0]])
    v *= np.sign(v @ (positions[2] - positions[0]))
    axes = np.eye(3)
    axes[:2, :2] = [u, v]
    origin = np.r_[positions[0], 0.0]
    fit = clocks["rate"] * a["xyz"] @ axes + origin
    diff = np.linalg.norm(fit - c["xyz"][lift], axis=1).max()
    if diff > 1e-6:
        raise ValueError("Frame inconsistency")
    clocks.update(
        axes=axes.tolist(), origin=origin.tolist(), max_position_difference=float(diff)
    )
    return axes


def durations():
    # Read only the separate calibration trials at each end. No path
    # outcomes are used to date a marked interval.
    file = json.loads(b.INPUT.read_bytes())
    clocks = b.beat.make()
    stats = []
    for k, panel in enumerate(file["panels"]):
        table = {r["from"]: r for r in panel["clocks"]}
        rows = []
        for mark, next_mark in zip(t.STOPS[:-1], t.STOPS[1:], strict=True):
            row = table[mark]
            if row["to"] != next_mark:
                raise ValueError("Wrong marks")
            rows.append(
                b.interval(
                    row,
                    clocks["panels"][k]["calibration"],
                    file["clock_trials"],
                    k == 0,
                )
            )
        stats.append(rows)
    return stats


def follow(a, c, clocks, axes, stats):
    left, right = [
        b.geometry(q["xyz"], q["code"], s, q["radius"])
        for q, s in zip((a, c), stats, strict=True)
    ]
    lower = np.minimum(left["lower"], right["lower"])

    def discrepancy(key, scale):
        return float(
            np.max(np.linalg.norm(scale * left[key] @ axes - right[key], axis=-1))
        )

    dt = np.array([[v["common"] for v in m] for m in stats])
    common = np.stack([dt[:, :, 0].max(axis=0), dt[:, :, 1].min(axis=0)], axis=1)
    if (common[:, 0] > common[:, 1]).any():
        raise ValueError("Interval mismatch")
    velocity = discrepancy("velocity", clocks["rate"])
    if (
        velocity
        > right["max_velocity_radius"] + clocks["rate"] * left["max_velocity_radius"]
    ):
        raise ValueError("Velocity mismatch")
    return lower > 0, {
        "velocity_error_per_home": [
            left["max_velocity_radius"],
            right["max_velocity_radius"],
        ],
        "max_velocity_difference": velocity,
        "max_direction_difference": discrepancy("bearing", 1.0),
        "bearing_error_per_home": [
            left["max_angular_radius"],
            right["max_angular_radius"],
        ],
        "common_modular_intervals": common.tolist(),
        "least_certified_singular_value": float(min(lower[lower > 0])),
        "nonplanar": int(np.sum(lower > 0)),
        "sightings": int(a["code"].size),
        "secants": int(len(lower) * 3),
        "velocities": int((left["lengths"] > 0).sum()),
    }


def lift(perm):
    return np.array([PAIRS.index(tuple(sorted((perm[i], perm[j])))) for i, j in PAIRS])


def electric(data, serial, a, nonplanar):
    # Compare histograms. Electric reports there have their own row
    # order, alphabet and orientation. No sort by trial frequency.
    panel = data["panels"][1]
    names = [PAIRS.index(tuple(sorted(b.decode(x, False)))) for x in panel["alphabet"]]
    held = Counter()
    for event in panel["reports"]:
        table = dict(event["links"])
        held[tuple(names[table[j]] for j in t.STOPS)] += event["copies"]
    weights = np.array([data["panels"][0]["reports"][i]["copies"] for i in serial])
    if sum(held.values()) != weights.sum() or weights.sum() != data["trials"]:
        raise ValueError("Missing records")
    released = Counter()
    for row, n in zip(a["code"], weights, strict=True):
        released[tuple(row)] += int(n)
    # Find the full class of bijections. Even the three registration
    # sightings between the optically equipped homes are not used here.
    keys = np.array(list(released))
    amounts = np.array(list(released.values()))
    table = np.zeros((10,) * 4, dtype=np.int64)
    for h, n in held.items():
        table[h] = n
    errors = []
    for perm in permutations(range(5)):
        overlap = np.minimum(table[tuple(lift(perm)[keys].T)], amounts).sum()
        errors.append((int(weights.sum() - overlap), perm))
    errors.sort()
    if errors[0][0] or not errors[1][0]:
        raise ValueError("Electric identification")
    perm = errors[0][1]
    origin = b.track.pilot_frame()[lift(perm)]

    def distances(x):
        return np.linalg.norm(x[:, None, :] - x, axis=-1)

    r, s = distances(a["xyz"]), distances(origin)
    scale = s[0, 1] / r[0, 1]
    miss = abs(r * scale - s)
    if miss.max() > 1e-7:
        raise ValueError("Held electric scale")
    return {
        "permutation": perm,
        "separate_ordered_histories": len(serial),
        "different_pair_paths": len(held),
        "matched_copies": int(weights.sum()),
        "next_permutation_rejects_at_least": errors[1][0],
        "next_total_variation": errors[1][0] / data["trials"],
        "material_units_per_home": float(scale),
        "largest_range_difference": float(miss.max()),
        "nonplanar_weight": float(weights[nonplanar].sum() / weights.sum()),
    }


def run():
    with np.load(t.FILE, allow_pickle=False) as data:
        a, c = panels(data)
        perm, mapping, meet = match(a, c)
        axes = frame(a, c, perm, mapping, meet)
        qualified, motion = follow(a, c, meet, axes, durations())
        for j, panel in ((0, a), (3, c)):
            panel["audit"]["early"] = fit_early(panel, data[f"earlier{j}"])
    # Earliest release records are paired cohorts. Assess the
    # inferred clock transformations only after the optical predictions.
    path = json.loads(t.PATHS.read_bytes())
    _, serial, start = t.tape()
    check = electric(path, serial, a, qualified)
    time_error = []
    for j, panel in ((0, a), (3, c)):
        time_error.append(
            float(abs(panel["launch"] - (t.RATES[j] * start + t.SHIFTS[j])).max())
        )
    return {
        **{k: path[k] for k in ("release", "run", "manifest_sha256", "guide")},
        "seed": 2026120202,
        "pulse_seed": 202612160731,
        "source": "Marked strict birth and replica pulse trains, using the regular planar scalar and supplied local controls at the stopped sightings.",
        "paths_sha256": digest(t.PATHS),
        "pilots_sha256": digest(t.PILOTS),
        "pulse_taps_sha256": digest(t.FILE),
        "times": t.TIMES,
        "absolute_reading_error": TOL,
        "homes": [a["audit"], c["audit"]],
        "matched": meet,
        "trajectory": motion,
        "electric": check,
        "after_reveal_launch_errors": time_error,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
