"""A rational cover of the entire real triangle of calibrated directions."""

import json
from math import lcm

from .chart import HERE

# Scale so all clipping inequalities have integer boundaries.
SCALE = 13 * lcm(*range(1, 10))


def clip(cell, j, lower=None, upper=None):
    """Intersect an open cell in u,v,u+v with one open strip."""
    w = list(cell)
    if lower is not None:
        w[j] = max(w[j], lower)
    if upper is not None:
        w[j + 3] = min(w[j + 3], upper)
    a, b, c, A, B, C = w
    # The sum on a nonempty open rectangle takes every value in (a+b,A+B).
    if a >= A or b >= B or max(c, a + b) >= min(C, A + B):
        return None
    return tuple(w)


def remove(cell, a, c, d):
    """Subtract one closed witness hexagon. Boundary lines are handled by closure."""
    assert SCALE % (13 * a) == 0 and abs(c - d) <= 7
    step = SCALE // (13 * a)
    bounds = [((13 * k - 4) * step, (13 * k + 4) * step) for k in (c, d, c + d)]
    trial = cell
    for j, (low, high) in enumerate(bounds):
        trial = clip(trial, j, low, high)
        if trial is None:
            return [cell]
    out = []
    for j, (low, high) in enumerate(bounds):
        for part in (clip(cell, j, upper=low), clip(cell, j, lower=high)):
            if part is not None:
                out.append(part)
        cell = clip(cell, j, low, high)
    return out


def certify():
    assert __debug__
    cells = [(0, 0, SCALE, SCALE, SCALE, 2 * SCALE)]
    trace = []
    for a in range(1, 10):
        used = []
        for c in range(a + 1):
            for d in range(max(0, c - 7), min(c + 7, a) + 1):
                tmp = [new for z in cells for new in remove(z, a, c, d)]
                if tmp != cells:
                    used.append([c, d])
                cells = tmp
        trace.append({"a": a, "targets": used, "cells_left": len(cells)})
    assert not cells
    return {
        "scale": SCALE,
        "max_separation": "2/13",
        "open_radius": "1/13",
        "sweep": trace,
    }


if __name__ == "__main__":
    result = certify()
    print([s["cells_left"] for s in result["sweep"]])
    (HERE / "cover.json").write_text(json.dumps(result, indent=2) + "\n")
