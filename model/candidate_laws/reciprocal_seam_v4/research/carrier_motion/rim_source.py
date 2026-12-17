"""Fix five preparations for two radii, using the measured colour pilot only.

The tetrahedron lives in orthonormal coordinates. Its centre and the
four partners are listed out of order before the two readers see them.
"""

import json

import numpy as np

from . import focus_source as src
from . import joined_motion as joint
from . import joined_range as r
from .registration import HERE, digest

PLAN = HERE / "rim_program.json"
SCALE = 2**42
RADIUS = 0.02
ORDER = (3, 2, 0, 4, 1)


def vertices():
    d = src.matrix()
    x = joint.points(d, "BACF", d)[src.ROWS]
    g = src.select(d[np.ix_(src.ROWS, src.ROWS)], (4, 2, 0, -1))
    centre = g @ x
    directions = np.array(
        [[0, 0, 0], [1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]
    ) / np.sqrt(3)
    return x, centre, directions


def make():
    t, _ = src.measure()
    x, centre, directions = vertices()
    m = np.column_stack([np.ones(5), x, (x * x).sum(axis=1)])

    def weights(point):
        return np.linalg.solve(m.T, np.r_[1, point, point @ point])

    launches = []
    for i in ORDER:
        w = [weights(centre + k * RADIUS * directions[i]) for k in (1, 2)]
        launch = src.inverse(t, *w)
        launches.append(
            np.rint(SCALE * np.stack((launch.real, launch.imag))).astype(int).tolist()
        )
    return {
        "manifest_sha256": json.loads(src.PILOT.read_bytes())["manifest_sha256"],
        "pilot_sha256": digest(src.PILOT),
        "ruler_sha256": digest(r.PLAN),
        "support": src.SITES,
        "cuts": src.CUTS,
        "scale": SCALE,
        "launches": launches,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
