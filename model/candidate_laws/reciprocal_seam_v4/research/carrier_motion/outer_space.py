"""Combine two independent arm calibrations with late exterior electric records."""

import json
from itertools import combinations
from math import sqrt

import numpy as np

from .outer_echo import EDGES, NAMES, OUTPUT
from .registration import HERE, digest

AXES = HERE / "local_axes.json"


def frame(home, signals):
    basis = np.array(home["basis"])
    gram = np.array(home["gram"])
    assert np.max(abs(basis @ basis.T - gram)) < 1e-12
    words = {k: np.array(t) for k, t in home["words"].items()}
    pts = {k: x @ basis for k, x in words.items()}
    tests = {}
    for i, j in combinations(NAMES, 2):
        key = "".join(sorted((i, j)))
        d = pts[j] - pts[i]
        length = np.linalg.norm(d)
        assert abs(length**2 - home["squares"][key]) < 1e-10
        err = home["square_errors"][key]
        tests[i + j] = {
            "step": d.tolist(),
            "length": length,
            "bearing": (d / length).tolist(),
            "range": [sqrt(length**2 - err), sqrt(length**2 + err)],
        }
    packets = []
    for case in signals:
        lo, hi = case["clock"]["duration"]
        dt = (lo + hi) / 2
        arrival = {}
        for label in NAMES:
            target = label
            route = [target]
            for k in range(5, 0, -1):
                prior = [
                    a for (a, b), t in case["visits"].items() if b == target and t == k
                ]
                if prior:
                    (target,) = prior
                route.append(target)
            assert target == "P"
            route = route[::-1]
            v = np.diff([pts[q] for q in route], axis=0) / dt
            arrival[label] = {
                "route": "".join(route),
                "mass": case["probabilities"][-1][label],
                "radius": case["errors"][-1][label],
                "velocity": v.tolist(),
            }
        center = []
        bound = []
        for at, (row, e) in enumerate(
            zip(case["probabilities"], case["errors"], strict=True)
        ):
            center.append(sum(row[s] * pts[s] for s in NAMES))
            # For a linear observable, a net crossing error contributes
            # at most one unit step times its error. The bound concerns
            # the calibrated frame at the central arm values.
            bound.append(
                sum(
                    case["radius"][8 + i] * np.linalg.norm(pts[b] - pts[a])
                    for i, (a, b) in enumerate(EDGES)
                    if case["visits"][a + b] <= at
                )
            )
            for name in NAMES:
                assert (
                    abs(
                        row[name]
                        - sum(
                            z["mass"]
                            for z in arrival.values()
                            if z["route"][at] == name
                        )
                    )
                    < 1e-10
                )
        mean = np.diff(center, axis=0) / dt
        assert (
            np.max(
                abs(
                    mean
                    - sum(h["mass"] * np.array(h["velocity"]) for h in arrival.values())
                )
            )
            < 1e-11
        )
        packets.append(
            {
                "arrivals": arrival,
                "centroid": np.array(center).tolist(),
                "centroid_weight_error": bound,
                "velocity": mean.tolist(),
                "duration": case["clock"]["duration"],
                "moving_speed": [1 / hi, 1 / lo],
            }
        )
    return {"ranges": tests, "records": packets}


def compare(axes, homes):
    p, w = [axes["homes"][k] for k in "PW"]
    a, b = map(np.array, (p["basis"], w["basis"]))
    q = np.array(axes["W_to_P"])
    assert np.array_equal(q @ q.T, np.eye(3))
    u, _, v = np.linalg.svd(b.T @ q @ a)
    turn = u @ v
    anchor = np.array(p["positions"]["W"])
    assert all(
        np.array_equal(w["words"][s] @ q + p["words"]["W"], p["words"][s])
        for s in NAMES
    )
    location = max(
        np.linalg.norm(w["positions"][s] @ turn + anchor - p["positions"][s])
        for s in NAMES
    )
    sight = 0
    for pair in homes["P"]["ranges"]:
        x, y = (homes[k]["ranges"][pair] for k in "PW")
        sight = max(sight, np.linalg.norm(y["bearing"] @ turn - x["bearing"]))
        assert max(x["range"][0], y["range"][0]) < min(x["range"][1], y["range"][1])
    tracks = []
    for j in range(2):
        x, y = (homes[k]["records"][j] for k in "PW")
        ratio = sum(y["duration"]) / sum(x["duration"])
        gaps = []
        for label in NAMES:
            f, g = x["arrivals"][label], y["arrivals"][label]
            assert f["route"] == g["route"]
            assert abs(f["mass"] - g["mass"]) <= f["radius"] + g["radius"]
            gaps.append(
                abs(np.array(g["velocity"]) @ turn * ratio - f["velocity"]).max()
            )
        tracks.append(
            {
                "speed_residual": max(gaps),
                "W_per_P": [
                    y["duration"][0] / x["duration"][1],
                    y["duration"][1] / x["duration"][0],
                ],
                "centroid_residual": max(
                    np.linalg.norm(
                        np.array(y["centroid"]) @ turn + anchor - x["centroid"], axis=1
                    )
                ),
                "mean_velocity_residual": max(
                    np.linalg.norm(
                        np.array(y["velocity"]) @ turn * ratio - x["velocity"], axis=1
                    )
                ),
            }
        )
    return {
        "position_residual": location,
        "bearing_residual": sight,
        "W_to_P": q.tolist(),
        "orthogonal": turn.tolist(),
        "W_in_P": anchor.tolist(),
        "passages": tracks,
    }


def make():
    axes, release = [json.loads(f.read_bytes()) for f in (AXES, OUTPUT)]
    assert axes["manifest_sha256"] == release["manifest_sha256"]
    homes = {
        k: frame(axes["homes"][k], report) for k, report in release["surveys"].items()
    }
    return {
        "manifest_sha256": release["manifest_sha256"],
        "axes": digest(AXES),
        "signal": digest(OUTPUT),
        "homes": homes,
        "agreement": compare(axes, homes),
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
