"""New terminal comparisons after the two-position forecast was fixed."""

import json

import numpy as np

from . import collision_paths as links
from . import collision_source as c
from .registration import HERE, digest

FILE = HERE / "collision_later.json"
STOPS = (11, 15, 19, 23)


def run():
    paths = links.read()
    arms = [c.taps(group, STOPS) for group in paths["arms"]]
    trials = []
    for bank, (path, ranks, n) in enumerate(paths["receivers"]):
        effect = c.response(path, ranks, n)
        records = []
        for k in STOPS:
            keys = list(c.PILOTS) + [f"{j}.{k}" for j in range(9)]
            a, b = [np.stack([arm[x] for x in keys]) for arm in arms]
            if bank:
                angle = 2 * np.pi / 3
                a = c.transmit(a, c.accepted(path[:2], angle))
                b = c.transmit(b, c.accepted(path[2:][::-1], angle))
            records.append(c.readings(effect, a, b).tolist())
        trials.append(
            {
                "receiver": path,
                "bookings": links.routing(paths, path, bool(bank)),
                "joint": records,
            }
        )
    return {
        "manifest_sha256": paths["manifest_sha256"],
        "apparatus_sha256": digest(links.FILE),
        "forecast_sha256": digest(HERE / "collision_forecast.json"),
        "stops": STOPS,
        "grid": c.GRID,
        "masks": c.MASKS,
        "pilots": c.PILOTS,
        "trials": trials,
    }


if __name__ == "__main__":
    print(json.dumps(run(), separators=(",", ":")))
