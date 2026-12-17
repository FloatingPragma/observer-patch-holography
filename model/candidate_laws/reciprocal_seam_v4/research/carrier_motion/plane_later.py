"""Score the frozen fit using direct planar traces at the spare receiver and later times.

These are calculations on the regular patch limit. The direct traces use angular
averaging of the unsummed planar contraction with the clock phase, analytically
integrated before digitization. No centre or velocity enters this calculation.
"""

import json

from . import plane_source as bench
from .outer_check import read
from .registration import HERE, digest

FIT = "6d250620ebb89dfe3fe972410a0221697b48598f8cdddd27eb3d51549aea0aca"
SOURCE = "cc2de96c332dbfb2f8eb907c580739a05f4f1a24447179f956af25aaad713ef1"
DATES = [0, 1, 4, 8]


def integrated(position, wait, spec):
    # Mean over unit vectors n in (smearing width, surface x, surface y)
    # of |V + gamma*n|^-4 with bilinear (complex) square. Integrate
    # the axial rational function. No normal location is required.
    ctx = bench.CTX
    x, w, tilt, g, age, f = spec
    v = [ctx.mpc(w, age + wait)]
    v.extend(ctx.mpc(a - b, -t) for a, b, t in zip(position, x, tilt, strict=True))
    s = sum(z * z for z in v)
    h = s + g * g
    mean = 1 / (h * h - 4 * g * g * s)
    return f * (s - g * g) * mean, f * 2j * g * mean


def make():
    assert digest(HERE / "plane_motion.json") == FIT
    assert digest(HERE / "plane_source.json") == SOURCE
    data = read("plane_source")
    homes = {}
    for h, pts in bench.GROUPS.items():
        rows = []
        for n, spec in enumerate(bench.schedule()):
            values = []
            for k in DATES:
                at = [bench.meter(h, integrated(p, k, spec)) for p in pts]
                if not k:
                    assert at[:4] == data["homes"][h]["cases"][n]
                values.append(at)
            rows.append(values)
        homes[h] = rows
    return {
        "forecast": FIT,
        "input": SOURCE,
        "waits": DATES,
        "marks": {
            h: [v["mark"] + k * v["pilots"]["lag"] for k in DATES]
            for h, v in data["homes"].items()
        },
        "calculated": homes,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
