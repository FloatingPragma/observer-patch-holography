"""Recover the location distribution from two electric powers on one arm.

A receiver gets its own clock marks, one port's bins and the earlier
material survey. The release order and the earlier forecasts enter no fit.
"""

import json
from fractions import Fraction as F
from itertools import pairwise
from math import exp, sqrt

import numpy as np

from . import seam_star as star
from . import seam_star_one as one
from .registration import HERE, digest

INPUT = HERE / "seam_laps_signs.json"
TRIALS = 2**68
SCALE = 64
ERROR = {2: F("5e-7"), 4: F("0.000135")}
CAP = {2: 0.006, 4: 0.00015}
R2 = 2 * ERROR[2]
R4 = ERROR[4] / 12
PAIR = ERROR[2] / 2


def failure(k):
    # An a priori Hoeffding event places all unknown hit rates within
    # 1e-7 of the measured frequencies. Bernstein applies on the cap.
    delta = (float(ERROR[k]) - 1e-8) / SCALE**k
    return 2 * (
        exp(-2 * TRIALS * 1e-14)
        + exp(-TRIALS * delta**2 / (2 * (CAP[k] + 1e-7 + delta / 3)))
    )


def powers(report):
    first = second = 0
    seen = set()
    for i, j, k, n in report["bins"]:
        key = (i, j)
        if key in seen or k not in ERROR or not 0 <= n <= TRIALS * CAP[k]:
            raise ValueError("Meter")
        seen.add(key)
        if k == 2 and abs(i) + abs(j) == 1:
            first += n if i else -n
        elif k == 4 and sorted((abs(i), abs(j))) == [1, 2]:
            second += n if (abs(i) == 2) == (i * j > 0) else -n
        else:
            raise ValueError("Settings")
    if len(seen) != 12:
        raise ValueError("Missing readings")
    return F(first * SCALE**2, 2 * TRIALS), F(second * SCALE**4, 96 * TRIALS)


def paired(report):
    cells = {}
    for i, j, k, n in report["pairs"]:
        if (
            (i, j) in cells
            or abs(i) != 1
            or abs(j) != 1
            or k != 2
            or not 0 <= n <= TRIALS * CAP[k]
        ):
            raise ValueError("Pair")
        cells[i, j] = i * j * n
    if len(cells) != 4:
        raise ValueError("Missing pair")
    return None, F(sum(cells.values()) * SCALE**2, 8 * TRIALS)


def read(panel, sites, meter=powers):
    a, b = panel["clock"]["passive"]
    dt = star.sr.ct.difference(b, a)
    rows = {}
    for cut in panel["cuts"]:
        number = None
        for k, mark in enumerate(cut["marks"]):
            lag = star.sr.ct.difference(mark, a) / dt
            possible = [j - k for j in range(6) if lag.lo <= j <= lag.hi]
            if len(possible) != 1 or (k and possible[0] != number):
                raise ValueError("Clock")
            number = possible[0]
        if len(cut["marks"]) != 2 or (cut["marked"] and number != 4):
            raise ValueError("Clock")
        index = 5 if cut["marked"] else number
        if index in rows:
            raise ValueError("Duplicate mark")
        reports = {u["reverse"]: meter(u) for u in cut["reports"]}
        if len(reports) != len(cut["reports"]) or set(reports) != {None, *sites}:
            raise ValueError("Orientations")
        rows[index] = [reports[s] for s in [None, *sites]]
    if sorted(rows) != list(range(6)):
        raise ValueError("Missing marks")
    return [rows[i] for i in range(6)]


def identify(panel, sites, survey, meter=powers):
    data = read(panel, sites, meter)
    tol = PAIR if meter == paired else R4
    values = [p for row in data for p in row]
    worst = max((abs(a - data[0][0][0]) for a, b in values if a is not None), default=0)
    if worst > 2 * R2:
        raise ValueError("Different square")
    home = panel["home"]
    pilot = min(abs(row[0][1]) for row in data)
    out = {
        "home": home,
        "port": panel["port"],
        "reference": float(data[0][0][1]),
    }
    if meter == powers:
        out.update(max_square_spread=float(worst), square=float(data[0][0][0]))
    if max(abs(b - data[0][0][1]) for ((_, b), *_) in data) > 2 * tol:
        raise ValueError("Different pilot")
    if pilot <= tol:
        if any((a is not None and abs(a) > R2) or abs(b) > tol for a, b in values):
            raise ValueError("Blind control")
        return out | {
            "resolved": False,
            "largest_contrast": float(max(abs(b) for a, b in values)),
        }
    radius = tol / pilot
    if radius > F(31, 10**6):
        raise ValueError("Resolution")
    graph, words, g = star.sr.survey(survey, home)
    origin = words[sites[0]]
    if set(graph[sites[0]]) != set(sites[1:]):
        raise ValueError("Wrong hub")
    axes = np.stack([words[label] - origin for label in sites[1:]])
    if not np.array_equal(axes @ axes.T, np.eye(3)):
        raise ValueError("Axes")
    metric = axes @ g @ axes.T
    lower = metric - 3 * star.sr.cm.GRAM * np.eye(3)
    if min(np.linalg.eigvalsh(lower)) < 0.105:
        raise ValueError("Material rank")
    dt = star.sr.jp.units(panel["clock"])["idle"]
    marks = []
    coords = []
    for n, row in enumerate(data):
        # Three orientation changes determine the outer probabilities.
        # The fourth is reserved to check their sum.
        scale = row[0][1]
        q = [(1 - pair[1] / scale) / 2 for pair in row[2:]]
        p = [1 - sum(q), *q]
        if min(p[1:]) < -radius or p[0] < -3 * radius:
            raise ValueError("Probability")
        check = (1 - row[1][1] / scale) / 2
        if abs(p[0] - check) > 4 * radius:
            raise ValueError("Reserved hub")
        if check < -radius or check > 1 + radius:
            raise ValueError("Hub range")
        # Intersect the confidence interval with the probability simplex.
        hub = (max(F(0), check - radius), min(F(1), check + radius))
        signed = [float(1 - 2 * u) for u in reversed(hub)]
        coords.append(q)
        x = np.array(q, float)
        entry = {
            "predicted": list(map(float, p)),
            "radii": [float(3 * radius), *([float(radius)] * 3)],
            "hub_check": float(check),
            "centre": (origin + x @ axes).tolist(),
            "layer_contrast": signed,
            "normal_speed_on_matched_programme": [x / 2 for x in signed],
        }
        if n:
            prior = 3 if n == 5 else n - 1
            dx = (x - np.array(coords[prior], float)) @ axes
            entry["velocity"] = (dx / np.mean(dt)).tolist()
            entry["velocity_error"] = float(
                (
                    6 * float(radius)
                    + np.linalg.norm(dx, 1) * (dt[1] - dt[0]) / (2 * np.mean(dt))
                )
                / dt[0]
            )
        marks.append(entry)
    jumps = [
        [a - b for a, b in zip(t, y, strict=True)] for y, t in pairwise(coords[:4])
    ]
    lo, hi = one.determinant(jumps, [2 * radius] * 3)
    contrast = float(coords[5][1] - coords[4][1])
    if contrast <= 2 * radius:
        raise ValueError("Unresolved mark")
    return out | {
        "resolved": True,
        "origin": origin.tolist(),
        "axes": axes.tolist(),
        "gram": g.tolist(),
        "clock_interval": dt,
        "radius": float(radius),
        "cuts": marks,
        "mark_change": [contrast - 2 * float(radius), contrast + 2 * float(radius)],
        "determinant": [float(lo), float(hi)],
        "six_volume_lower": float(min(abs(lo), abs(hi))) * sqrt(np.linalg.det(lower)),
    }


def compare(p, k):
    a, b = np.array(p["axes"]), np.array(k["axes"])
    R = b.T @ a
    t = np.array(p["origin"]) - k["origin"] @ R
    metric = np.array(p["gram"])
    dt = np.mean(k["clock_interval"]) / np.mean(p["clock_interval"])
    if np.max(abs(R.T @ np.array(k["gram"]) @ R - metric)) > 2 * star.sr.cm.GRAM:
        raise ValueError("Metric")
    dx = dv = 0.0
    for x, y in zip(p["cuts"], k["cuts"], strict=True):
        if np.any(
            abs(np.array(x["predicted"]) - y["predicted"])
            > np.array(x["radii"]) + y["radii"]
        ):
            raise ValueError("Locations")
        dx = max(dx, star.scale(metric, x["centre"] - (y["centre"] @ R + t)))
        if "velocity" in x:
            dv = max(dv, star.scale(metric, x["velocity"] - dt * (y["velocity"] @ R)))
    return {
        "rotation": R.tolist(),
        "translation": t.tolist(),
        "clock_ratio": float(dt),
        "max_centre": dx,
        "max_velocity": dv,
    }


def check(team, source):
    rows = [*source["reserve"], source["reserve_marked"]]
    out = star.score({"locations": rows[0]["outcomes"], "cuts": team["cuts"][1:]}, rows)
    hub = max(
        abs(x["hub_check"] - y["counts"][0] / star.sr.cm.N)
        for x, y in zip(team["cuts"][1:], rows, strict=True)
    )
    if hub > team["radius"] + star.BIN:
        raise ValueError("Hub")
    return out | {"hub_max": hub}


def by_meter(data, survey, meter):
    results = [
        identify(p, data["sites"], survey["survey"], meter) for p in data["panels"]
    ]
    active = [x for x in results if x["resolved"]]
    control = [x for x in results if not x["resolved"]]
    assert len(active) == len(control) == 2 and active[0]["home"] != active[1]["home"]
    consensus = compare(*active)
    source = json.loads(star.INPUT.read_bytes())
    assert source["star_sha256"] == data["star_sha256"]
    assert source["reserve"][0]["outcomes"] == data["sites"]
    for team in active:
        team["tested"] = check(team, source)
    return {"active": active, "control": control, "consensus": consensus}


def make():
    data = json.loads(INPUT.read_bytes())
    survey = json.loads(star.sr.INPUT.read_bytes())
    assert data["trials"] == TRIALS and data["scale"] == SCALE
    assert data["manifest_sha256"] == survey["manifest_sha256"]
    short = by_meter(data, survey, paired)
    full = by_meter(data, survey, powers)
    for x, y in zip(short["active"], full["active"], strict=True):
        assert x["home"] == y["home"]
        compare(x, y)
    return {
        "manifest_sha256": data["manifest_sha256"],
        "signs_sha256": digest(INPUT),
        "survey_sha256": digest(star.sr.INPUT),
        "location_sha256": digest(star.INPUT),
        "field_failure_bound": 960 * (failure(2) + failure(4)),
        "square_only": short,
        "two_powers": full,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
