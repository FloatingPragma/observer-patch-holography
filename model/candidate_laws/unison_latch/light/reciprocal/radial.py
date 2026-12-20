"""Kinematic schedules for a returning free clock and subsequent relay.

Lengths and elapsed times are in units c=T=1. The metric is supplied.
"""

import json
from pathlib import Path
from math import asinh, cosh, sinh, sqrt
import numpy as np

from ....unison_reply import packet
from ..refinement import chart
from ..windows import acquire, held, paths, response, schedule, single
from . import fresh

OUT = Path(__file__).with_suffix(".json")
R = response.RHO / response.LIGHT
BETA = 1 / 8
CYCLES = 2048
SPEED = response.STEP / response.LIGHT


def patch(beta):
    h = sqrt(1 - beta**2) / R
    free = 2 * beta / h * asinh(sinh(h / 2) / beta) if h else 1.0
    # Areal radius of the radial geodesic at its turning point.
    low = R / cosh(h / 2)
    speed = sqrt(1 - beta**2 / (1 - (h * low) ** 2)) if h else 0.0
    return dict(H=h, free=free, relay=1 - free, low_radius=low, launch_speed=speed)


def null_times(chords, beta):
    h = patch(beta)["H"]
    if h == 0:
        return chords
    return 2 * beta / h * np.arcsinh(h * chords / (2 * beta))


def frames(info):
    edges, n = chart.bearings(info)
    home = chart.unit(n[np.asarray(info["faces"])].sum(axis=1))
    points = np.vstack([chart.unit(n[edges].sum(axis=1)), home])
    chords = R * np.linalg.norm(points[:, None] - points[None, :], axis=2)
    _, slot = schedule.sites(info)
    grouped = {}
    for name, beta in [
        ("patch", BETA),
        ("gentle", 0.5),
        ("stationary", 1.0),
        ("moving", 1.0),
    ]:
        times = null_times(chords, beta)
        free = patch(BETA if name == "moving" else beta)["free"]
        priority = float(times[120:, 120:][slot >= 0].max())
        if name == "moving":
            # Priorities can be sent at departure. A flat null ray to
            # each receiver catches it before the end of the free interval.
            priority = (priority + excursion()) * free
        grouped[name] = dict(cost=times, free=free, priority=priority)
    return slot, grouped


def excursion():
    return sqrt(1 - patch(BETA)["free"] ** 2) / (2 * CYCLES)


def masks(info):
    # Slow signals constrained to the screen, also when that screen moves.
    edges, n = chart.bearings(info)
    nearest = np.arccos(np.clip(n @ n.T, -1, 1))
    np.fill_diagonal(nearest, 0)
    theta = nearest[edges].min(axis=1)
    _, bins = response.shell(info)
    for r in [R, R + excursion()]:
        np.testing.assert_array_equal(np.ceil(r * theta / SPEED), bins)
    return bins.size


def fit(records, slot, models):
    rows = []
    for seed, (i, t, _) in records.items():
        if i["level"] != 1 or len(t["lab"]) != i["passes"]:
            raise ValueError("wrong tape")
        for w, q in enumerate(t["lab"], 1):
            row = dict(seed=seed, write=w)
            for name, m in models.items():
                result = schedule.solve(m["cost"], slot, q)
                row[name] = max(m["free"], m["priority"]) + result["budget"]
            rows.append(row)
    stats = {}
    for name in models:
        worst = max(rows, key=lambda x: x[name])
        stats[name] = dict(
            passed=sum(r[name] <= 1 for r in rows),
            max_time=worst[name],
            where=[worst["seed"], worst["write"]],
        )
    return dict(writes=len(rows), summary=stats, times=rows)


def forecast(records):
    panels = [single.panel(key, i, t) for key, (i, t, _) in records.items()]

    def pooled(k):
        return single.score(
            {
                label: np.concatenate([r[k][label] for r in panels])
                for label in panels[0][k]
            }
        )

    return dict(at12=pooled(1), all_vertices=pooled(2), cases=[r[0] for r in panels])


def report():
    controls = paths.controls()
    ordinary = {k[0]: v for k, v in held.load()}
    reserve = {k[0]: v for k, v in fresh.load()}
    info = controls[202612913][0]
    for i, _, _ in {**controls, **ordinary, **reserve}.values():
        assert i["faces"] == info["faces"]
    slot, models = frames(info)
    return dict(
        receipts=[
            packet.digest(p[0])
            for p in (
                acquire.paths("opening"),
                held.paths("held"),
                fresh.paths("fresh"),
            )
        ],
        instruments=masks(info),
        radius=R,
        slow=SPEED,
        patch=patch(BETA),
        flat_speed=2 * CYCLES * excursion(),
        relative_excursion=excursion() / R,
        models={
            label: dict(
                free=m["free"],
                priority=m["priority"],
                two_echoes=float(
                    4
                    * null_times(
                        2 * R,
                        BETA if label == "patch" else 0.5 if label == "gentle" else 1.0,
                    )
                ),
            )
            for label, m in models.items()
        },
        earlier=fit({**controls, **ordinary}, slot, models),
        reserve=fit(reserve, slot, models),
        field=forecast(reserve),
    )


if __name__ == "__main__":
    data = report()
    print(data["models"])
    for k in ("earlier", "reserve"):
        print(k, data[k]["writes"], data[k]["summary"])
    print(data["field"]["at12"], data["field"]["all_vertices"])
    OUT.write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
