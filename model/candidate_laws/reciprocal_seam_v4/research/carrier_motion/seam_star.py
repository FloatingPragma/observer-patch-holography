"""Recover signed motion from each home's electric comparisons.

A booked transfer calibrates the field. Neither the release order nor
the target coefficients of the field or the terminal outcomes enter.
"""

import json
from itertools import combinations
from math import exp, sqrt

import numpy as np

from . import seam_ruler as sr
from .registration import HERE, digest

INPUT = HERE / "seam_star_signs.json"
SHOTS = 2**65
BAND = 80
EPS = 1.5e-7
BIN = sr.jp.EPS


def contrast(pair):
    cold, hot = pair
    if any(v < 0 or v > SHOTS for v in cold + hot):
        raise ValueError("Electric bin")
    return np.array(
        [(a - b) * 2 * BAND / SHOTS for a, b in zip(hot, cold, strict=True)]
    )


def calibrate(panel):
    labs = sorted(row["leaf"] for row in panel["pilot"])
    readings = {z["leaf"]: z["records"] for z in panel["pilot"]}
    # Rows are local receiver directions. Columns are full-transfer names.
    J = np.array([[float(a == b) for a in labs] for b in panel["ports"]])
    p, r = [
        np.stack([contrast(readings[k][t]) for k in labs], axis=1) for t in range(2)
    ]
    H, G = p + J, r - p
    if len(J) == 3:
        # On this triple G is a common multiple of H.
        F = round(9 * np.sum(G * H) / np.sum(H * H)) * np.eye(3)
    else:
        pair = max(
            combinations(range(3), 2), key=lambda ij: abs(np.linalg.det(H[:, ij]))
        )
        if abs(np.linalg.det(H[:, pair])) < 0.01:
            raise ValueError("Two independent receiver responses needed")
        F = np.rint(9 * G[:, pair] @ np.linalg.inv(H[:, pair]))
    # The small integers are suggestions. The defect against the actual
    # measurements enters the allowance even if rounding is imperfect.
    L = (F - 9 * np.eye(len(F))) @ J + 9 * H
    P = np.rint(L)
    defect = max(abs(9 * G - F @ H).ravel())
    snap = max(abs(P - L).ravel())
    gain = max(abs(F).sum(axis=1))
    radius = defect + snap + (9 + gain + 9 + 18 + gain) * 2 * EPS + 1e-12
    if radius > 3e-5:
        raise ValueError("Pilot cancellation")
    return labs, F, P, float(radius), float(defect), float(snap)


def sparse(P, d, radius):
    accepted = []
    for i, c in enumerate(P.T):
        lo, hi = -1.0, 1.0
        for a, y in zip(c, d, strict=True):
            if a == 0:
                if abs(y) > radius:
                    lo, hi = 1.0, -1.0
            else:
                lo = max(lo, (y / a) - radius / abs(a))
                hi = min(hi, (y / a) + radius / abs(a))
        if lo <= hi:
            accepted.append((i, lo, hi))
    if len(accepted) != 1:
        raise ValueError("Unresolved transfer")
    return accepted[0]


def scale(g, x):
    x = np.asarray(x)
    return sqrt(max(0, float(x @ g @ x)))


def identify(panel, survey):
    home = panel["home"]
    labs, F, P, error, defect, snap = calibrate(panel)
    graph, words, gram = sr.survey(survey, home)
    (hub,) = [k for k in words if set(graph[k]) == set(labs)]
    origin = words[hub]
    axes = np.stack([words[k] - origin for k in labs])
    if not np.array_equal(axes @ axes.T, np.eye(3)):
        raise ValueError("Unresolved directions")
    G = axes @ gram @ axes.T
    smallest = float(min(np.linalg.eigvalsh(G)) - 3 * sr.cm.GRAM)
    if smallest <= 0.105:
        raise ValueError("Gram margin")
    distances = [
        scale(gram, words[i] - words[j]) for i, j in combinations([hub, *labs], 2)
    ]
    cal = panel["clock"]
    a, b = cal["passive"]
    dt = sr.jp.units(cal)["idle"]
    unit = sr.ct.difference(b, a)
    reports = {}
    for row in panel["cuts"]:
        n, m = [sr.ct.difference(h, a) / unit for h in row["clock"]]
        candidate = [
            k
            for k in range(1, 1 + len(panel["cuts"]))
            if n.lo <= k <= n.hi and m.lo <= k + 1 <= m.hi
        ]
        if len(candidate) != 1 or candidate[0] in reports:
            raise ValueError("Clock registration")
        r, s = contrast(row["current"]), contrast(row["next"])
        d = 9 * s - F @ r
        i, lo, hi = sparse(P, d, error)
        q = (lo + hi) / 2
        v = sorted([q1 / t for q1 in (lo, hi) for t in dt])
        reports[candidate[0]] = {
            "current": r.tolist(),
            "next": s.tolist(),
            "difference": d.tolist(),
            "arm": labs[i],
            "transfer": [lo, hi],
            "rate": [v[0], v[-1]],
            "local_velocity": (q * axes[i] / np.mean(dt)).tolist(),
        }
    p = np.zeros(3)
    ep = np.zeros(3)

    def altitude(metric):
        return 1 / sqrt(float(np.linalg.inv(metric).sum()))

    height = altitude(G)
    low = G - 3 * sr.cm.GRAM * np.eye(3)
    heights = [altitude(low), altitude(G + 3 * sr.cm.GRAM * np.eye(3))]
    if len({reports[j]["arm"] for j in (1, 2, 3)}) != 3:
        raise ValueError("Three independent transfers needed")
    volume = sqrt(np.linalg.det(low))
    for j in (1, 2, 3):
        v, w = reports[j]["transfer"]
        if v <= 0 <= w:
            raise ValueError("Unresolved motion")
        volume *= min(abs(v), abs(w))
    for step in sorted(reports):
        z = reports[step]
        i = labs.index(z["arm"])
        lo, hi = z["transfer"]
        p[i] += (lo + hi) / 2
        ep[i] += (hi - lo) / 2
        occ = np.r_[1 - p.sum(), p]
        rad = np.r_[ep.sum(), ep]
        if np.min(occ + rad) < 0 or np.max(occ - rad) > 1:
            raise ValueError("Impossible occupation")
        z.update(
            {
                "predicted": occ.tolist(),
                "radii": rad.tolist(),
                "local_centre": (origin + p @ axes).tolist(),
                "height": float(height * p.sum()),
                "height_bounds": [
                    float(heights[0] * (p.sum() - ep.sum())),
                    float(heights[1] * (p.sum() + ep.sum())),
                ],
                "vector_radius": float(ep.sum()),
            }
        )
    return {
        "home": home,
        "locations": [hub, *labs],
        "origin": origin.tolist(),
        "axes": axes.tolist(),
        "gram": gram.tolist(),
        "eigenvalue_lower": smallest,
        "distances": distances,
        "height_unit": height,
        "height_band": heights,
        "six_times_volume_lower": float(volume),
        "clock_interval": dt,
        "F": F.tolist(),
        "P": P.tolist(),
        "cancellation": defect,
        "rounding": snap,
        "component_error": error,
        "cuts": [reports[i] for i in sorted(reports)],
    }


def compare(left, right):
    if left["locations"] != right["locations"]:
        raise ValueError("Events")
    R = np.array(right["axes"]).T @ left["axes"]
    t = np.array(left["origin"]) - right["origin"] @ R
    dev = max(abs(np.array(left["gram"]) - R.T @ np.array(right["gram"]) @ R).ravel())
    if dev > 2 * sr.cm.GRAM:
        raise ValueError("Metric")
    shift = max(abs(np.array(left["distances"]) - right["distances"]))
    dx = dv = 0.0
    for x, y in zip(left["cuts"], right["cuts"], strict=True):
        if x["arm"] != y["arm"] or max(x["transfer"][0], y["transfer"][0]) > min(
            x["transfer"][1], y["transfer"][1]
        ):
            raise ValueError("Transfers")
        dx = max(
            dx, scale(left["gram"], x["local_centre"] - (y["local_centre"] @ R + t))
        )
        ratio = np.mean(right["clock_interval"]) / np.mean(left["clock_interval"])
        dv = max(
            dv,
            scale(
                left["gram"], x["local_velocity"] - ratio * (y["local_velocity"] @ R)
            ),
        )
    return {
        "right_to_left": R.tolist(),
        "translation": t.tolist(),
        "gram_difference": float(dev),
        "clock_ratio": float(ratio),
        "distance_gap": float(shift),
        "position_gap": dx,
        "velocity_gap": dv,
    }


def score(team, counts):
    worst = bound = 0.0
    for z, r in zip(team["cuts"], counts, strict=True):
        assert r["outcomes"] == team["locations"] and sum(r["counts"]) == sr.cm.N
        diff = abs(np.array(r["counts"]) / sr.cm.N - z["predicted"])
        allowed = np.array(z["radii"]) + BIN
        if np.any(diff > allowed):
            raise ValueError("Reserved occupation")
        worst = max(worst, float(max(diff)))
        bound = max(bound, float(max(allowed)))
    return {"comparisons": 4 * len(counts), "max_error": worst, "max_allowance": bound}


def control(panel, final, survey):
    truncated = panel.copy()

    def mark(record):
        a, b = panel["clock"]["passive"]
        return sr.ct.centre(
            sr.ct.difference(record["clock"][0], a) / sr.ct.difference(b, a)
        )

    last = max(panel["cuts"], key=mark)
    truncated["cuts"] = [r for r in panel["cuts"] if r is not last] + [final]
    changed = identify(truncated, survey)
    return changed["cuts"][-1]


def unrestricted(panel, records):
    """The order can vary across preparations. Use all three local arms."""
    labs, F, P, error, _, _ = calibrate(panel)
    local = panel["home"]
    a, b = panel["clock"]["passive"]
    unit = sr.ct.difference(b, a)
    cuts = {}
    for row in records:
        n, m = [sr.ct.difference(x, a) / unit for x in row["clock"]]
        (j,) = [
            i
            for i in range(1, len(records) + 1)
            if n.lo <= i <= n.hi and m.lo <= i + 1 <= m.hi
        ]
        if j in cuts:
            raise ValueError("Duplicate exposure")
        y, v = contrast(row["current"]), contrast(row["next"])
        d = 9 * v - F @ y
        mat = P
        bound = np.full(len(d), error)
        if local in labs:
            # Three outward signs sum to the change at this leaf. The
            # two quiet contacts alone annihilate the common component.
            mat = np.vstack([P, [int(local == key) for key in labs]])
            d = np.r_[d, y.sum() + contrast(row["extra"])[0]]
            bound = np.r_[bound, 6 * EPS]
        inv = np.linalg.inv(mat)
        q = inv @ d
        costs = abs(inv) @ bound
        cuts[j] = {
            "signed": q.tolist(),
            "radius": costs.tolist(),
            "first_pair": d.tolist(),
        }
    occ = np.zeros(3)
    rad = np.zeros(3)
    for i in sorted(cuts):
        row = cuts[i]
        occ += row["signed"]
        rad += row["radius"]
        row.update(
            {
                "predicted": np.r_[1 - occ.sum(), occ].tolist(),
                "radii": np.r_[rad.sum(), rad].tolist(),
            }
        )
    return [cuts[i] for i in sorted(cuts)]


def make():
    data = json.loads(INPUT.read_bytes())
    tree = json.loads(sr.INPUT.read_bytes())
    assert data["manifest_sha256"] == tree["manifest_sha256"]
    assert (
        data["band"] == BAND
        and data["field_trials"] == SHOTS
        and data["terminal_trials"] == sr.cm.N
    )
    # The full inversion opens no trial labels or outcomes.
    free = [unrestricted(p, p["cuts"]) for p in data["panels"]]
    mixed = [
        unrestricted(p, [row])
        for p, row in zip(data["panels"], data["unlabelled"], strict=True)
    ]
    teams = [identify(p, tree["survey"]) for p in data["panels"]]
    shared = compare(*teams)
    for team, panel, trial in zip(
        teams, data["panels"], data["mark_then_return"], strict=True
    ):
        new = control(panel, trial, tree["survey"])
        old = team["cuts"][-1]
        gain = [
            new["transfer"][0] - old["transfer"][1],
            new["transfer"][1] - old["transfer"][0],
        ]
        if new["arm"] != old["arm"] or gain[0] <= 0:
            raise ValueError("Mark contrast")
        team["marked"] = new
        team["change"] = gain
    for team, blind, plain in zip(teams, mixed, free, strict=True):
        team["without_schedule"] = plain
        team["mixed"] = blind[0]
        value = sum(blind[0]["signed"])
        e = sum(blind[0]["radius"])
        a, b = team["height_band"]
        team["mixed_height"] = [(value - e) * a, (value + e) * b]
        team["full_held"] = score(
            {"locations": team["locations"], "cuts": plain + blind},
            [*data["reserve"], data["reserve_unlabelled"]],
        )
        team["held"] = score(team, data["reserve"])
        team["control_held"] = score(
            {"locations": team["locations"], "cuts": [team["marked"]]},
            [data["reserve_marked"]],
        )
    return {
        "signs_sha256": digest(INPUT),
        "ruler_sha256": digest(sr.INPUT),
        "manifest_sha256": data["manifest_sha256"],
        "per_mean": EPS,
        "field_failure_bound": 400 * exp(-2 * SHOTS * ((EPS - 1e-9) / (2 * BAND)) ** 2),
        "teams": teams,
        "consensus": shared,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
