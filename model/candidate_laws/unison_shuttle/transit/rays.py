"""Bracketing station labels on a measured charge passage in one sealed history."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from . import carriers, order, surveys
from .ranges import HERE, STATIONS
from ..current.read import layers
from ..cycles import paths

START, STOP, END = 561, 750, 900
DATES = np.arange(START, STOP + 1)
KEY = "1020040"


def passage():
    trips = json.loads((HERE / "carriers.json").read_bytes())["histories"][KEY]
    trails = json.loads((HERE / "trail.json").read_bytes())["histories"][KEY]
    assert trips["passages"][1][:5] == [0, START, 1019, STOP, 1]
    return trips["manifest"], np.asarray(trails[1]["homes"])


def measure(root):
    manifest, homes = passage()
    info, tape, digest = surveys.open_survey(root, 0)
    assert digest == manifest
    tags, q, _ = carriers.complete_tracks(info, tape, END)
    ids = tags[DATES - 1, homes]
    if ids.min() < 0 or ids.min() != ids.max() or not np.all(q[DATES - 1, homes] == 1):
        raise ValueError("charge not continuous")
    mesh, left, right, *_ = paths.arrangements(info, tape["lab"])
    rings = order.rings(info["faces"])
    table = np.zeros((len(homes), 2, 5), dtype="<i2")
    for axis, step in enumerate((1, -1)):
        start, end, combine = (
            (1, STOP, np.maximum) if step == 1 else (END, START, np.minimum)
        )
        last = np.full((mesh.n, 5), start - step, dtype="<i2")
        for t in range(start, end + step, step):
            if t != start:
                old = last.copy()
                slot = t - 1 if step == 1 else t
                for group in layers(mesh, left[slot], right[slot])[::step]:
                    a, b = mesh.pair[group].T
                    last[a] = last[b] = combine(last[a], last[b])
                for g in rings:
                    combine.at(last, g, combine.reduce(old[g], axis=1)[:, None, :])
            last[list(STATIONS), np.arange(5)] = t
            if START <= t <= STOP:
                table[t - START, axis] = last[homes[t - START]]
    if table.min() < 1 or table.max() > END:
        raise ValueError("censored ray")
    if (table[:, 0] > DATES[:, None]).any() or (table[:, 1] < DATES[:, None]).any():
        raise ValueError("inverted labels")
    return dict(
        plan=sha256((HERE / "RAYS_PLAN.md").read_bytes()).hexdigest(),
        manifest=digest,
        stations=list(STATIONS),
        homes=homes.tolist(),
        digest=sha256(table.tobytes()).hexdigest(),
        brackets=table.tolist(),
    )


if __name__ == "__main__":
    print(json.dumps(measure(Path(sys.argv[1])), indent=1))
