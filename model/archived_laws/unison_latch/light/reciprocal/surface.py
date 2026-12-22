"""Compare a screen-only delay rule, surface travel and the radial schedule."""

import json
from pathlib import Path
import numpy as np

from ..windows import paths, schedule
from . import radial, orders, sky

OUT = Path(__file__).with_suffix(".json")


def report():
    info = paths.controls()[202612914][0]
    points = sky.directions(info)
    slots, models = radial.frames(info)
    patch = models["patch"]
    # Use only the angular arguments and two scalar constants on the screen.
    q = points @ points.T
    np.fill_diagonal(q, 1)
    theta = np.arccos(np.clip(q, -1, 1))
    length = radial.R * theta
    z = np.sqrt(1 - radial.BETA**2) / radial.BETA
    kernel = 2 * radial.R / z * np.arcsinh(z * np.sin(theta / 2))
    error = float(np.max(abs(kernel - patch["cost"])))
    if error > 1e-12:
        raise ValueError("wrong boundary map")
    priority = float(length[120:, 120:][slots >= 0].max())
    cache = {}
    panels = {}
    for name in orders.GROUPS:
        receipt, labels, visits = orders.raw(name)
        values = []
        for v in visits:
            key = v.tobytes()
            if key not in cache:
                cache[key] = schedule.solve(length, slots, v)["budget"]
            values.append(cache[key])
        worst = int(np.argmax(values))
        panels[name] = dict(
            receipt=receipt,
            writes=len(values),
            critical=list(labels[worst]),
            max_arc_cost=values[worst],
            after_priority=sum(priority + d <= 1 for d in values),
            after_return=sum(max(priority, patch["free"]) + d <= 1 for d in values),
        )
    return dict(
        kernel_error=error,
        priority=priority,
        panels=panels,
        writes=sum(p["writes"] for p in panels.values()),
        after_priority=sum(p["after_priority"] for p in panels.values()),
        after_return=sum(p["after_return"] for p in panels.values()),
        maximum_duration=priority + max(p["max_arc_cost"] for p in panels.values()),
    )


if __name__ == "__main__":
    data = report()
    print({k: v for k, v in data.items() if k != "panels"})
    OUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
