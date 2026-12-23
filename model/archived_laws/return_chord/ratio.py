"""What the simultaneous disks say without choosing the phase per crossing."""

import json
from pathlib import Path


def odds_bounds(mode):
    # Image of a disk under z -> 1/z - 1. Negative d gives the exterior.
    c = complex(mode["real"], mode["imag"])
    r = mode["radius"]
    d = abs(c) ** 2 - r**2
    if abs(d) < 1e-12:
        return 0.0, None
    distance = abs(c.conjugate() / d - 1)
    radius = r / abs(d)
    if d < 0:
        return max(0.0, radius - distance), None
    return max(0.0, distance - radius), distance + radius


def bounds(panels):
    fast, slow = (panels[k]["modes"] for k in ("majority", "unanimous"))
    limits = [(odds_bounds(a), odds_bounds(b)) for a, b in zip(fast, slow, strict=True)]
    lower = max([0.0] + [b / u for (_, u), (b, _) in limits if u])
    ends = [v / a for (a, _), (_, v) in limits if a > 0 and v is not None]
    return lower, min(ends) if ends else None


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("stopping.json").read_bytes())
    for size, receipt in data.items():
        print(size, bounds(receipt["panels"]))
