"""Uniform kinematic bounds for every record-compatible decoding in the tested class."""

import json
from itertools import combinations
from math import sqrt

import numpy as np

from .outer_check import read
from .outer_echo import EDGES, NAMES
from .registration import HERE, digest


def calibration(axes, angles):
    # The four-valued filter alphabet is a property of the booked detector.
    # Each side fixes its three angles independently from arrivals.
    common = {}
    d = 1 / sqrt(5)
    for h in "PW":
        home = axes["homes"][h]
        sign = angles["labs"][h]["direct_angles"]
        g = np.array(sign["home_gram"])
        r = sign["off_diagonal_radius"]
        exact = np.eye(3)
        for i, j in combinations(range(3), 2):
            (hit,) = [x for x in (-1, -d, d, 1) if abs(g[i, j] - x) <= r]
            exact[i, j] = exact[j, i] = hit
        if np.max(abs(np.array(home["gram"]) - exact)) > home["gram_error"]:
            raise ValueError("Stock and arrival angles disagree")
        assert np.linalg.eigvalsh(exact)[0] > 0.105
        common[h] = exact
    q = np.array(axes["W_to_P"])
    assert np.array_equal(q @ common["P"] @ q.T, common["W"])
    a = axes["homes"]["P"]["words"]
    b = axes["homes"]["W"]["words"]
    assert all(np.array_equal(b[u] @ q + a["W"], a[u]) for u in NAMES)
    w = np.array([np.subtract(a[v], a[u]) for u, v in EDGES])
    assert np.array_equal(np.diag(w @ common["P"] @ w.T), np.ones(len(w)))
    separations = {}
    for i, j in combinations(NAMES, 2):
        z = np.subtract(a[j], a[i])
        l2 = z @ common["P"] @ z
        assert l2 > 0
        separations[i + j] = l2
        for h in "PW":
            f = axes["homes"][h]
            k = "".join(sorted(i + j))
            assert abs(f["squares"][k] - l2) <= f["square_errors"][k]
    return common["P"], w, separations


def shared(signals, steps, gram):
    # The same release is matched by the recorded opening. Reconstruction
    # is independent up to this comparison of certified intervals.
    p, w = signals
    assert all(p[k] == w[k] for k in ["visits", "source_cut"])
    qs = []
    for obs in signals:
        x = np.array([obs["crossed"][e] for e in EDGES])
        r = np.array(obs["radius"][8:16])
        qs.append([x - r, x + r])
    lower = np.maximum(qs[0][0], qs[1][0])
    upper = np.minimum(qs[0][1], qs[1][1])
    if not np.all((lower > 0) & (lower <= upper) & (upper < 1)):
        raise ValueError("No common positive transfer")
    # All eight edges feed an empty child, so all terminal masses and the
    # intervening cut distributions follow by conservation alone.
    interval = {s: np.array([float(s == "P")] * 2) for s in NAMES}
    time = {h: s["clock"]["duration"] for h, s in zip("PW", signals, strict=True)}
    rows = []
    for mark in range(1, 6):
        group = [i for i, u in enumerate(EDGES) if p["visits"][u] == mark]
        for i in group:
            a, b = EDGES[i]
            assert interval[b].max() == 0
            interval[a] -= np.array([upper[i], lower[i]])
            interval[b] += np.array([lower[i], upper[i]])
        assert all(x[0] > 0 or x[1] == 0 for x in interval.values())
        # Triangle inequality in the common Gram. A crossing contributes
        # one step, even when the frame is reoriented by the other home.
        dl = float(sum((upper[i] - lower[i]) / 2 for i in group))
        z = ((lower[group] + upper[group]) / 2) @ steps[group]
        length = float(sqrt(z @ gram @ z))
        assert length > dl
        speed = {}
        for h, (lo, hi) in time.items():
            rho = (1 / lo - 1 / hi) / 2
            factor = (1 / hi + 1 / lo) / 2
            speed[h] = {
                "mean_velocity_word": (z * factor).tolist(),
                "mean_velocity_error": dl / lo + rho * length,
                "mean_speed": [(length - dl) / hi, (length + dl) / lo],
                "moving_speed": [1 / hi, 1 / lo],
            }
        rows.append(
            {
                "step": mark,
                "mass_intervals": {s: x.tolist() for s, x in interval.items()},
                "mean_step_word": z.tolist(),
                "mean_step_error": dl,
                "mean_bearing_sine_error": dl / length,
                "clock_units": speed,
            }
        )
    return {
        "source_cut": p["source_cut"],
        "transfers": {e: [a, b] for e, a, b in zip(EDGES, lower, upper, strict=True)},
        "cuts": rows,
    }


def make():
    files = [
        "local_axes",
        "local_axes.checks",
        "outer_echo",
        "outer_follow",
        "outer_net",
        "outer_space",
    ]
    axes, angles, signals, follow, prior, space = map(read, files)
    inputs = {k: digest(HERE / (k + ".json")) for k in files}
    assert (
        space["signal"] == inputs["outer_echo"]
        and space["axes"] == inputs["local_axes"]
    )
    assert angles["inputs"]["local_axes.json"] == inputs["local_axes"]
    assert (
        follow["previous"] == inputs["outer_net"]
        and prior["previous"] == inputs["outer_echo"]
    )
    assert all(
        t["manifest_sha256"] == signals["manifest_sha256"]
        for t in (axes, angles, space, follow, prior)
    )
    gram, steps, l2 = calibration(axes, angles)
    result = []
    for n in range(2):
        for h in "PW":
            assert [s["extra"] for s in follow["surveys"][h][n]].count(0) == 1
        report = [signals["surveys"][h][n] for h in "PW"]
        result.append(shared(report, steps, gram))
    return {
        "manifest_sha256": signals["manifest_sha256"],
        "inputs": inputs,
        "gram": gram.tolist(),
        "squares": l2,
        "releases": result,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
