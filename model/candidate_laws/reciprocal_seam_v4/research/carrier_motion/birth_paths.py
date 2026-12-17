"""Recorded paths with independently read duration and three displacement vectors."""

import json
from collections import Counter
from math import asin, pi, sqrt

import numpy as np

from . import birth_beat as beat
from . import birth_track as track
from .registration import HERE, digest

INPUT = HERE / "birth_paths_signs.json"
RADIUS = sqrt(2) * 1.6e-7 + sqrt(20) * 1e-8 + 1e-10


def decode(letter, stock):
    if stock:
        if sorted(letter) != [1, 1, 1, 4, 5]:
            raise ValueError("Stock")
        return (letter.index(4), letter.index(5))
    if len(letter) != 4:
        raise ValueError("Link")
    charge = np.diff(np.r_[0, -np.asarray(letter[::-1]), 0]).tolist()
    if sorted(charge) != [-3, 0, 1, 1, 1]:
        raise ValueError("Conservation")
    return (charge.index(0), charge.index(-3))


def interval(record, clock, shots, stock):
    first, last = clock["modular_gap"]
    seen = set()
    low, high = [], []
    strength = []

    def sign(row):
        return complex(*(2 * np.array(row) / shots - 1))

    for item in record["markers"]:
        seen.add(decode(item["read"], stock))
        u, v = sign(item["first"]), sign(item["last"])
        if min(abs(u), abs(v)) <= RADIUS:
            raise ValueError("Clock contrast")
        strength.extend([abs(u), abs(v)])
        angle = np.angle(v / u)
        e = asin(RADIUS / abs(u)) + asin(RADIUS / abs(v))
        if not e < angle < pi - e:
            raise ValueError("Clock orientation")
        low.append((angle - e) / last)
        high.append((angle + e) / first)
    if len(low) != 20 or seen != set(track.PAIRS) or max(low) > min(high):
        raise ValueError("Reset")
    return {
        "min_contrast": float(min(strength)),
        "common": [float(max(low)), float(min(high))],
        "all_branches": [float(min(low)), float(max(high))],
    }


def read(record, raw, clock, stock):
    if (
        record["home"] != clock["home"]
        or abs(clock["calibration"]["beat"] - raw["reference_frequency"]) > 1e-6
    ):
        raise ValueError("Wrong comparison")
    table = {c["from"]: c for c in record["clocks"]}
    times = [raw["start"]]
    stats = []
    for _ in range(3):
        c = table.pop(times[-1])
        times.append(c["to"])
        stats.append(interval(c, clock["calibration"], raw["clock_trials"], stock))
    if table or len(set(times)) != 4:
        raise ValueError("Chain")
    alphabet = [decode(a, stock) for a in record["alphabet"]]
    if set(alphabet) != set(track.PAIRS):
        raise ValueError("Labels")
    paths = Counter()
    for r in record["reports"]:
        by_tag = dict(r["links"])
        if set(by_tag) != set(times) or len(r["links"]) != 4 or int(r["copies"]) < 1:
            raise ValueError("Marks")
        branch = tuple(alphabet[by_tag[k]] for k in times)
        if set(branch[0]) != {1, 2}:
            raise ValueError("Birth")
        paths[branch] += int(r["copies"])
    if sum(paths.values()) != raw["trials"]:
        raise ValueError("Mass")
    return times, stats, paths


def geometry(basis, pairs, stats, e):
    x = basis[pairs]
    d = np.diff(x, axis=1)
    length = np.linalg.norm(d, axis=2)
    bands = np.array([s["common"] for s in stats])
    dt = bands.mean(axis=1)
    speed = d / dt[None, :, None]
    radius = (
        2 * e + np.linalg.norm(speed, axis=2) * np.ptp(bands, axis=1) / 2
    ) / bands[:, 0]
    # Give a bearing only to an actual move. A stay has zero velocity.
    live = pairs[:, :-1] != pairs[:, 1:]
    if (length[live] <= 2 * e).any():
        raise ValueError("Stationary ambiguity")
    bearing = np.zeros_like(d)
    bearing[live] = d[live] / length[live, None]
    lower = np.linalg.svd(d, compute_uv=False)[:, -1] - 2 * sqrt(3) * e
    return {
        "positions": x,
        "lengths": length,
        "bearing": bearing,
        "velocity": speed,
        "max_angular_radius": float(asin(2 * e / min(length[live]))),
        "max_velocity_radius": float(radius.max()),
        "lower": lower,
    }


def make():
    raw = json.loads(INPUT.read_bytes())
    assert raw["colour_sha256"] == digest(track.COLOUR)
    controls = json.loads(track.SURFACE.read_bytes())
    survey = track.frame(
        track.signal(controls["probes"]["turned"][0], controls["digits"])
    )
    x, error = survey
    y = track.pilot_frame()
    origin, *axes = track.IDX
    u, _, v = np.linalg.svd(y[axes] - y[origin])
    O = u @ v
    shift = y[origin] - x[origin] @ O
    clocks = beat.make()
    assert raw["manifest_sha256"] == clocks["manifest_sha256"]
    a, b = [
        read(r, raw, cal, i == 0)
        for i, (r, cal) in enumerate(zip(raw["panels"], clocks["panels"], strict=True))
    ]
    if a[0] != b[0] or a[2] != b[2]:
        raise ValueError("Different reports")
    overlap = []
    for t, s in zip(a[1], b[1], strict=True):
        l = max(t["common"][0], s["common"][0])
        h = min(t["common"][1], s["common"][1])
        if l > h:
            raise ValueError("Different durations")
        overlap.append([l, h])
    histories = sorted(a[2])
    weights = np.array([a[2][p] for p in histories])
    pairs = np.array(
        [[track.born.SITES.index(tuple(sorted(z))) for z in p] for p in histories]
    )
    left, right = (
        geometry(x, pairs, a[1], error["position_radius"]),
        geometry(y, pairs, b[1], 1e-11),
    )
    bound = np.minimum(left["lower"], right["lower"])
    index = bound > 0
    best = int(np.argmax(weights * index))

    def diff(key, offset=0.0):
        return float(np.linalg.norm(left[key] @ O + offset - right[key], axis=-1).max())

    return {
        "manifest_sha256": raw["manifest_sha256"],
        "input_sha256": digest(INPUT),
        "domain": "Stock positions are marked at all four stops on each path, including the release. Each duration is inferred from extra trials with the same earlier record.",
        "tags": a[0],
        "clocks": [a[1], b[1]],
        "common_intervals": overlap,
        "path_types": len(histories),
        "sighting_paths": len(set(map(tuple, pairs))),
        "certified_types": int(index.sum()),
        "certified_fraction": float(weights[index].sum() / weights.sum()),
        "largest_bearing_error": max(q["max_angular_radius"] for q in (left, right)),
        "largest_velocity_error": max(q["max_velocity_radius"] for q in (left, right)),
        "max_distance_difference": float(abs(left["lengths"] - right["lengths"]).max()),
        "max_position_difference": diff("positions", shift),
        "max_velocity_difference": diff("velocity"),
        "max_bearing_chord": diff("bearing"),
        "example": {
            "ordered": histories[best],
            "probability": float(weights[best] / weights.sum()),
            "minimum_singular_lower": float(bound[best]),
            "steps": left["lengths"][best].tolist(),
            "two_views": [
                {
                    key: f[key][best].tolist()
                    for key in ("positions", "bearing", "velocity")
                }
                for f in (left, right)
            ],
        },
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
