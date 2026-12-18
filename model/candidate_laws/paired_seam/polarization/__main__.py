"""Run the finite selection, observer comparison and held-out predictions."""

from dataclasses import asdict
import json

from ...reciprocal_seam_v5.spheres import PINS
from ...reciprocal_seam_v6.geometry import load_sphere
from .experiment import REFERENCE_STEP, REFERENCE_TURNS, SIGNAL_STEP, SIGNAL_TURNS, compare
from .hole import release
from .law import Law, hopping
from .selection import select, transport_bounds


def calculate(level):
    g = load_sphere(level)
    t = hopping(g)
    law = Law()
    measurement = compare(g, t, law)
    row = {
        "level": level, "sha256": PINS["levels"][str(level)]["archive"],
        "mean_arc": float(g["arc"].mean()), "transport": transport_bounds(t),
        "primary": measurement,
        "changed_cost": {value: select(g, t, Law(cost=value)) for value in (8, 60)},
    }
    if level <= 2:
        row["held_out_removal"] = release(g, t, law, measurement)
    if level == 1:
        row["changed_cost_readings"] = {
            value: compare(g, t, Law(cost=value)) for value in (8, 60)}
    return row


def main():
    report = {
        "source": "Paired Seam, finite port polarization. Calculated occupation contrasts.",
        "wiring_release": PINS["release"], "seed": PINS["seed"],
        "law": Law(), "blocks": Law().blocks(),
        "active": {"step": SIGNAL_STEP, "turns": SIGNAL_TURNS, "tilt": (0.4, -0.6, 0.1)},
        "erased": {"step": REFERENCE_STEP, "turns": REFERENCE_TURNS, "tilt": (-0.1, 0.7, 0.3)},
        "spheres": [calculate(level) for level in range(1, 5)],
    }
    print(json.dumps(report, indent=2, allow_nan=False, default=asdict))


if __name__ == "__main__":
    main()
