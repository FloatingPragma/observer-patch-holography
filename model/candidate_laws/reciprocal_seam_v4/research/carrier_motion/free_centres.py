"""The first three active records at B need only one terminal histogram.

With the order of contacts fixed, nothing that leaves B can move again
in this first round. The later rounds test the separate current forecast
on all locations. No exit is selected in either comparison.
"""

import json
from math import exp, log, pi, sqrt

import numpy as np

from . import free_pooling as pool
from . import free_reading as f
from . import joined_motion as joint
from .focus_reading import active_intervals
from .free_motion import largest
from .registration import HERE, digest

LAND = HERE / "free_landings.json"
CLOCK = HERE / "free_clock.json"
EPS = 0.00016
SHOTS = 2**30
VISITS = [(2, "F"), (3, "A"), (6, "C")]
PEERS = "FAC"
B = f.r.NAMES.index("B")


def times(cal):
    readings = active_intervals(cal, "B", VISITS)
    for t, l in VISITS:
        readings.update(active_intervals(cal, l, [(t, "B")]))
    for k in readings.values():
        lo, hi = k["bounds"]
        assert 1.11 < lo < pi / (2 * log(4)) < hi < 1.16
    b, peers = [
        np.array([readings[e]["interval"] for e in group])
        for group in (["B" + l for l in PEERS], [l + "B" for l in PEERS])
    ]
    assert max(abs(b - peers)) < 0.0002
    return readings, b, peers


def exits():
    # Only use the support rule: a visit can move a mark between its ends.
    layers = json.loads((HERE / "end_map.json").read_bytes())["layers"]
    possible = {"B"}
    contacts = []
    for t in range(1, 6):
        for e in layers[t % 5]:
            if possible.intersection(e):
                assert "B" in e and len(possible.intersection(e)) == 1
                contacts.append((t + 1, next(iter(set(e) - possible))))
                possible.update(e)
    assert contacts == VISITS
    return contacts


def first_round(terminal, x, dt):
    z = terminal[joint.index(PEERS)]
    assert min(z) - EPS > 0.1248
    # Treat the three frequencies as free. No splitting ratio enters here.
    directions = x[joint.index(PEERS)] - x[B]
    assert abs(directions @ directions.T - f.r.GRAM).max() < 1e-12
    delta = z[:, None] * directions
    centres = x[B] + np.vstack([np.zeros(3), delta.cumsum(axis=0)])
    return z, centres, delta / dt[:, None]


def analyse(observed, forecast, grid, x, dt):
    assert (
        observed.shape == (16, 9)
        and np.all(observed >= 0)
        and np.all(observed.sum(axis=1) == SHOTS)
    )
    actual = observed / SHOTS
    z, p, v = first_round(actual[5], x, dt)
    freq = abs(actual - forecast).max()
    assert freq < EPS
    # The first two exits persist through cut 6. Reversing their order
    # would leave no sighting at F at the first stop.
    early = abs(np.array([actual[1, 5], actual[2, 0]]) - z[:2])
    assert early.max() < 2 * EPS and actual[1, 5] > 0.499
    # Rank from the untreated acquisition alone, with no grid rounding.
    long = actual[np.array(f.CUTS) - 1] @ x
    delta = np.diff(long, axis=0)
    sigma = np.linalg.svd(delta, compute_uv=False)[-1]
    assert np.linalg.norm(x - x[B], axis=1).max() < 4
    assert sigma - 2 * sqrt(3) * 36 * EPS > 0.076
    assert largest(np.diff(grid[np.array(f.CUTS) - 1] @ x, axis=0) - delta) < 72 * (
        EPS + 24 * f.EPS
    )
    return {
        "exit_fractions": z.tolist(),
        "active_positions": p.tolist(),
        "active_velocities": v.tolist(),
        "speeds": np.linalg.norm(v, axis=1).tolist(),
        "earlier_exit_max_error": early.max(),
        "F_at_first_stop": actual[1, 5],
        "max_forecast_error": freq,
        "period_positions": long.tolist(),
        "period_velocities": (delta / dt.sum()).tolist(),
        "period_min_singular": sigma,
    }


def make():
    exits()
    data = json.loads(LAND.read_bytes())
    plan = json.loads(pool.PLAN.read_bytes())
    masks = json.loads(pool.POOL.read_bytes())
    cal = json.loads(CLOCK.read_bytes())
    for k in ("manifest_sha256", "registration_sha256", "holders"):
        assert data[k] == cal[k] == masks[k]
    assert data["forecast_sha256"] == digest(pool.PLAN) and plan == pool.make()
    assert data["attempts"] == SHOTS and data["launch"] == "B"
    readings, b, peers = times(cal)
    d = f.src.matrix()
    x = {l: joint.points(d, f.src.ANCHORS[l], d) for l in "CD"}
    u, c = joint.align(x["D"], x["C"])
    answers = {}
    for l, dt in zip("CD", (b, peers), strict=True):
        grid, _ = pool.infer(masks["receivers"][l])
        answers[l] = analyse(
            np.array(data["sightings"][l]),
            np.array(plan["sighting_numerators"]) / pool.SCALE,
            grid,
            x[l],
            dt,
        )
    differences = {}
    for prefix in ("active", "period"):
        for label in ("positions", "velocities"):
            k = prefix + "_" + label
            shift = c if label == "positions" else 0
            differences[k] = largest(
                np.array(answers["D"][k]) @ u + shift - answers["C"][k]
            )
    assert differences["active_positions"] <= 6 * EPS
    assert differences["active_velocities"] < 0.0004
    assert differences["period_positions"] < 72 * EPS
    assert differences["period_velocities"] < 0.008
    return {
        "manifest_sha256": data["manifest_sha256"],
        "ruler_sha256": digest(f.r.PLAN),
        "forecast_sha256": digest(pool.PLAN),
        "clock_sha256": digest(CLOCK),
        "landings_sha256": digest(LAND),
        "active_intervals": readings,
        "survey": answers,
        "D_to_C_max": differences,
        "sign_failure_bound": 2 * 96 * exp(-f.N * (f.EPS - 1e-10) ** 2 / 2),
        "sighting_failure_bound": 2 * 288 * exp(-2 * SHOTS * (EPS - 1e-10) ** 2),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
