"""Position and velocity from directional counts. The reader has no launch key."""

import json
from math import atan, pi

import numpy as np

from .registration import HERE, digest

DATA = HERE / "seam_count_source.json"
RULER = HERE / "seam_ranges.json"
EPS = 4e-6


def row(t):
    if t == 0:
        return np.array([4 / pi, 0.0])
    return (2 / pi) * np.array(
        [
            1 / (1 + t * t) + atan(t) / t,
            (3 * t * t + 1) / (2 * t * (1 + t * t))
            + atan(t) * (3 * t * t - 1) / (2 * t * t),
        ]
    )


def census(reading, shots):
    x = np.asarray(reading["draws"]) / shots
    assert np.all(x >= 0) and np.all(x.sum(axis=1) == 1)
    h = x[:, 1] + x[:, 2]
    assert (
        h.min() > 0.183
        and np.max(abs(x[:, 0] + x[:, 1:4].sum(axis=1) - 2 / np.e)) < 2 * EPS
    )
    return (x[:, 1] - x[:, 2]) / h, h


def calibration(home):
    ruler = json.loads(RULER.read_bytes())["reports"][home]
    t = ruler["clock_leads"]["L"]
    assert t[1] - t[0] < 0.000011
    return sum(t) / 2, np.array([sum(q) / 2 for q in ruler["points_before_sign"]["L"]])


def fit(readings, shots, home):
    dt, origin = calibration(home)
    rows = [s for s in readings if s["role"] == "training"]
    assert np.array_equal([s["axis"] for s in rows], np.tile(np.eye(3), (2, 1)))
    marks = np.array([s["mark_128"] for s in rows]).reshape(2, 3) / 128 + dt
    assert np.all(marks == marks[:, 0, None])
    m = np.stack([row(t) for t in marks[:, 0]])
    mat = np.linalg.inv(m)
    y, h = zip(*(census(s, shots) for s in rows), strict=True)
    result = np.einsum("ij,jkn->ink", mat, np.array(y).reshape(2, 3, -1))
    error = (2 * EPS / 0.183 + 2 * 5.5e-6 + 1e-9) * np.sum(abs(mat), axis=1)
    assert np.max(error) < 0.00021
    return {
        "origin": origin.tolist(),
        "comparison_times": marks[:, 0].tolist(),
        "signed_determinant": float(np.linalg.det(m)),
        "initial_offsets": result[0].tolist(),
        "velocities": result[1].tolist(),
        "detected_fractions": np.mean(np.array(h), axis=0).tolist(),
        "component_radii": error.tolist(),
    }


def verify(readings, shots, home, solution):
    shift, _ = calibration(home)
    x, v = np.array(solution["initial_offsets"]), np.array(solution["velocities"])
    worst = 0
    misses = np.zeros((3, len(x)), bool)
    n = 0
    for s in readings:
        if s["role"] != "reserve":
            continue
        a = np.array(s["axis"])
        a = a / np.linalg.norm(a)
        time = s["mark_128"] / 128 + shift
        y, h = census(s, shots)
        i, r = row(time)
        p = (i * x + r * v) @ a
        tol = (
            abs(row(time)) @ solution["component_radii"] * np.sum(abs(a))
            + 2 * EPS / h
            + 2 * 5.5e-6
        )
        assert np.all(abs(p - y) <= tol)
        worst = max(worst, float(np.max(abs(p - y))))
        n += len(y)
        for j, q in enumerate(
            [-p, (i * x + r * v) @ (a * np.array([1, 1, -1])), (i * x) @ a]
        ):
            misses[j] |= abs(q - y) > tol
    return {
        "held": n,
        "worst_held": worst,
        "opposite_excluded": int(sum(misses[0])),
        "normal_reflection_excluded": int(sum(misses[1])),
        "stationary_excluded": int(sum(misses[2])),
    }


def compare(out):
    p, q = out["L"], out["R"]
    gaps = {}
    for t in (0, 1, 3, 5):
        x, y = [
            np.array(o["initial_offsets"]) + t * np.array(o["velocities"]) + o["origin"]
            for o in (p, q)
        ]
        y[:, 0] = q["origin"][0] - y[:, 0]
        gaps[str(t)] = float(np.max(np.linalg.norm(x - y, axis=1)))
    v = np.array(p["velocities"])
    cross = np.array(q["velocities"]) * np.array([-1, 1, 1])
    return {
        "max_position_gaps": gaps,
        "max_velocity_gap": float(np.linalg.norm(v - cross, axis=1).max()),
        "min_launch_and_velocity_singular_value": float(
            np.linalg.svd(np.column_stack([p["initial_offsets"], v]), compute_uv=False)[
                -1
            ]
        ),
    }


def make():
    d = json.loads(DATA.read_bytes())
    assert digest(HERE / "seam_ranges_source.json") == d["clock_comparison"]
    assert digest(HERE / "seam_drive.json") == d["preparation"]
    teams = {k: fit(x, d["shots"], k) for k, x in d["panels"].items()}
    for k, team in teams.items():
        team["checks"] = verify(d["panels"][k], d["shots"], k, team)
    return {
        "inputs": {path.name: digest(path) for path in (DATA, RULER)},
        "per_bin": EPS,
        "teams": teams,
        "consensus": compare(teams),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
