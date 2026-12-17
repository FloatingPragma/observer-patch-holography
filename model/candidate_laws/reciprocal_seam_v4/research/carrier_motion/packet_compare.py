"""Score the two blinded experiments after the map and grid are fixed.

Only the scoring functions see the keys or the withheld site counts.
Coordinate changes are from the previous arm survey, never fitted to motion.
"""

import json
from fractions import Fraction as F
from itertools import product
from math import exp, sqrt

import numpy as np

from . import packet_map as fit
from .outer_check import read
from .registration import HERE, digest

H = sqrt((1 - 2 / sqrt(5)) / 3)
SITE = 4e-7


def placement(homes, axes):
    p, w = homes["P"], homes["W"]
    Q = np.array(axes["W_to_P"])
    turn = np.linalg.solve(w["basis"], Q @ np.array(p["basis"]))
    anchor = np.array(p["positions"][fit.NAMES.index("W")])
    assert np.max(abs(turn.T @ turn - np.eye(3))) < 1e-12
    assert np.max(abs(w["positions"] @ turn + anchor - p["positions"])) < 1e-12
    assert np.linalg.norm(w["normal"] @ turn + p["normal"]) < 1e-12
    return turn, anchor


def cube(p, grid):
    """Check the rounded right inverse over rationals, allowing for column errors."""
    R = [[F(v, grid["scale"]) for v in u] for u in grid["allocation"]]
    assert all(sum(col) == 0 for col in zip(*R, strict=True))
    cost = [sum(map(abs, x)) for x in R]
    x = [[F(v) for v in row] for row in p["positions"]]
    end = p["certificate"]["terminal"]
    z = [
        x[i]
        + [
            sum(F(a) * v for a, v in zip(row, col, strict=True)) - x[i][j]
            for j, col in enumerate(zip(*x, strict=True))
        ]
        for i, row in enumerate(end)
    ]
    defect = max(
        sum(
            abs(sum(z[i][k] * R[i][j] for i in range(9)) - int(k == j))
            for j in range(6)
        )
        for k in range(6)
    )
    centering = max(
        abs(sum(col) / 9 - F(b))
        for col, b in zip(zip(*z, strict=True), grid["center"], strict=True)
    )
    eps = F(289, 10**6)
    assert p["certificate"]["calibration_error"][-1] + 1e-10 < float(eps)
    assert centering < F(1, 10**12) and defect < F(1, 10**7)
    rho = defect + eps * sum(cost)
    guarantee = (1 - rho) / (9 * max(cost)) - eps - centering
    headroom = F(1, 9) - F(grid["steps"], grid["den"]) * max(cost)
    assert guarantee > F(56, 10000) and headroom > F(19, 10000)
    return {
        "defect": float(defect),
        "response_error": float(rho),
        "half_width": float(guarantee),
        "min_weight": float(headroom),
    }


def decode(home, cal, counts, shots, alignment):
    """One decoder per home. No codebook, trial order or opposite panel."""
    rows = cal["late"]
    counts = np.array(counts, object)
    if (
        counts.shape[1] != 8
        or counts.min() < 0
        or counts.max() > shots
        or fit.SHOTS % shots
    ):
        raise ValueError("Expected eight signed counts in range")
    a = cal["free"][rows]
    y = (counts - shots // 2).T * (fit.SHOTS // shots)
    z, r, b = fit.inverse(a[:, 1:] - a[:, 0:1], y - a[:, 0:1], 25, 10)
    mu = np.vstack([1 - z.sum(axis=0), z]).T
    x = np.array(home["positions"])
    dr = np.array(home["certificate"]["terminal"]) @ x - x
    turn, offset = alignment
    prediction = np.column_stack([(mu @ x) @ turn + offset, (mu @ dr) @ turn])
    ex = np.linalg.norm(x[1:] - x[0], axis=1) @ r
    ed = (
        home["certificate"]["calibration_error"][-1]
        + np.linalg.norm(dr[1:] - dr[0], axis=1) @ r
    )
    return prediction, {
        "position_bound": ex,
        "change_bound": ed,
        "rank": b,
        "min_weight": mu.min() - r.sum(),
    }


def compare_grid(homes, labs, old, grid, trials, align):
    forecasts = {}
    score = {}
    for h in "PW":
        cal = fit.train(labs[h], old[h])
        assert grid["detectors"][h] == cal["late"]
        ans, res = decode(
            homes[h],
            cal,
            trials["reports"][h],
            trials["shots"],
            align if h == "W" else (np.eye(3), np.zeros(3)),
        )
        forecasts[h] = ans
        score[h] = res
    sep = grid["radius"]
    opened = np.array(trials["opened"])
    assert sorted(map(tuple, opened)) == list(product((-1, 0, 1), repeat=6))
    for h, ans in forecasts.items():
        res = score[h]
        radius = (
            max(res["position_bound"], res["change_bound"]) + grid["distance_error"]
        )
        err = np.max(abs(ans - grid["center"] - sep * opened))
        assert err <= radius < sep / 2 and res["min_weight"] > 0
        correct = np.all(np.rint((ans - grid["center"]) / sep) == opened, axis=1)
        res.update(correct=int(sum(correct)), error=err, total_bound=radius)
    gap = np.linalg.norm(
        (forecasts["P"] - forecasts["W"]).reshape(-1, 2, 3), axis=2
    ).max(axis=0)
    assert all(
        gap[i] < sum(u[key] for u in score.values())
        for i, key in enumerate(("position_bound", "change_bound"))
    )
    return {"cases": len(opened), "readings": score, "between": gap.tolist()}


def sites(home, records, weights, slab):
    """Width from two independent cohorts. Fraction in the far layer in each."""
    packets = home["packets"]
    x = np.array(home["positions"])

    def values(key):
        return np.asarray([v[key] for v in packets])

    for p, mu in zip(packets, weights, strict=True):
        for mode in ["late", "combined"]:
            assert (abs(mu - p[mode]["weights"]) <= p[mode]["error"]).all()
    gap = abs(records - values("prob")[:, None])
    assert (gap <= SITE + values("site_error")[:, None]).all()
    gap_x = np.linalg.norm(records @ x - values("positions")[:, None], axis=-1)
    assert (
        gap_x <= values("pos_error")[:, None] + SITE * np.linalg.norm(x, axis=-1).sum()
    ).all()
    z = values("level")
    r = values("level_error")
    one, two = np.moveaxis(records @ slab, 1, 0)
    width = z * (1 - z)
    check = ((1 - one) * two + one * (1 - two)) / 2
    sample = SITE * min(slab.sum(), len(slab) - slab.sum())
    assert (abs(width - check) <= r * (1 + r) + sample).all()
    # Lower standard deviation over all allowed terminal fractions.
    l, u = z[:, -1] - r[:, -1], z[:, -1] + r[:, -1]
    assert (l > 0).all() and (u < 1).all()
    return {
        "frequency_gap": gap.max(),
        "position_gap": gap_x.max(),
        "width_variance_gap": H * H * np.max(abs(width - check)),
        "terminal_sd_floor": H * np.sqrt(np.minimum(l * (1 - l), u * (1 - u))).min(),
        "position_radius": values("pos_error").max(),
    }


def overlaps(homes, alignment):
    turn, anchor = alignment
    gaps = []
    for p, w in zip(homes["P"]["packets"], homes["W"]["packets"], strict=True):
        pos = np.linalg.norm(p["positions"] - (w["positions"] @ turn + anchor), axis=1)
        assert np.all(pos <= np.add(p["pos_error"], w["pos_error"]))
        h = abs(np.add(p["level"], w["level"]) - 1)
        assert np.all(h <= np.add(p["level_error"], w["level_error"]))

        # Work back to length in the common number of identified intervals.
        def scale(q):
            l, u = q["clock"]["duration"]
            return 2 * l * u / (l + u)

        rate = scale(w) / scale(p)
        speeds = []
        for a, b in zip(p["velocities"], w["velocities"], strict=True):
            assert a["endpoints"] == b["endpoints"]
            # Compare velocities per matched write, expressed in P's nominal unit.
            v = np.linalg.norm(a["mean"] - rate * (b["mean"] @ turn))
            assert v <= a["error"] + rate * b["error"]
            speeds.append(v)
        gaps.append([pos.max(), h.max(), max(speeds), speeds[-1], rate])
    return {
        "center": max(z[0] for z in gaps),
        "layer": max(z[1] for z in gaps),
        "velocity": max(z[2] for z in gaps),
        "whole_velocity": max(z[3] for z in gaps),
        "clock_ratio": gaps[0][4],
    }


def make():
    keys = (
        "packet_returns",
        "packet_map",
        "packet_sites",
        "packet_grid",
        "packet_trials",
        "local_axes",
        "outer_returns",
        "packet_audit",
    )
    raw, m, s, g, t, axes, old, audit = map(read, keys)
    hashes = {k: digest(HERE / (k + ".json")) for k in keys}
    assert g["map"] == s["forecast"] == audit["map"] == hashes["packet_map"]
    assert (
        m["inputs"]["packet_returns"] == hashes["packet_returns"]
        and t["input"] == hashes["packet_grid"]
    )
    assert all(
        q["manifest_sha256"] == m["manifest_sha256"]
        for q in (s, g, t, raw, axes, old, audit)
    )
    assert (
        t["shots"] == 2**70
        and t["band"] == 64
        and s["trials"] == 2**48
        and s["labels"] == fit.NAMES
    )
    homes = m["homes"]
    transform = placement(homes, axes)
    grid = compare_grid(homes, raw["labs"], old["surveys"], g, t, transform)
    cohorts = np.array(s["records"]) / s["trials"]
    assert cohorts.shape == (10, 2, 6, 9) and (cohorts.sum(axis=3) == 1).all()
    weights = np.array([[u.get(z, 0) for z in fit.NAMES] for u in raw["key"]])
    checks = {}
    for h, home in homes.items():
        level = np.array([sum(axes["homes"][h]["words"][s]) for s in fit.NAMES])
        checks[h] = sites(home, cohorts, weights, level)
    # Sampling bounds conditional on the declared independent shot model.
    # Continuous dwell measure. Include all endpoints, even those
    # absent from an individual launch, and both signs of the tail.
    assert (
        audit["max_displacement"] < 0.44
        and old["bounds"][0] < 5.38
        and old["bounds"][1] < 1.74
    )
    assert 3 * 1.74 + 2 * 0.44 * 5.38 < 12 and 9 * (1 + np.pi**2 / 32) ** 10 < 133
    tail = 266 * 5.38 * exp(-0.5 * ((64 - 12) / 5.38) ** 2)
    miss = sum(
        2 * k * exp(-2 * n * (err / width) ** 2)
        for k, n, err, width in [
            (10000, 2**74, 4.9e-9, 128),
            (11664, 2**70, 19.9e-9, 128),
            (1080, 2**48, 3.99e-7, 1),
        ]
    )
    return {
        "manifest_sha256": m["manifest_sha256"],
        "inputs": hashes,
        "cube": cube(homes["P"], g),
        "grid": grid,
        "sites": checks,
        "comparison": overlaps(homes, transform),
        "sampling": miss,
        "clock_sampling": 2 * 274 * exp(-2 * 2**48 * (2.5e-7 - 1e-12) ** 2),
        "tail": tail,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
