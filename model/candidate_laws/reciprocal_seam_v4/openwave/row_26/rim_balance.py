"""Conditional static optical survey with one sampled interior mark per trial."""

from fractions import Fraction as F
import json
from math import log
from pathlib import Path

import numpy as np

OUT = Path(__file__).with_suffix(".json")
SOURCE = OUT.with_name("matched_sources.json")


def lapse_cube(y, area, volume, hidden):
    """y is squared optical radius on the unit target inside a radius-two rim."""
    return (
        1
        + area * (5 * y - 3) / 2
        + volume * (5 / 2) * (1 - y)
        + hidden * y * (1 - y) ** 2
    )


def launch(area, volume, hidden):
    """Integrate trial marks directly. The outer receiver clock has N=1."""
    # For b < 1 and u = sqrt(1 - b²), Lambert rim measure is (u/2) du.
    # The target chord has duration 2u. A random outer-clock mark is
    # uniform on [0,4], including the part past the exit.
    points, weights = np.polynomial.legendre.leggauss(8)
    crossings = mark = wrong = 0.0
    for u, weight in zip((1 + points) / 2, weights / 2, strict=True):
        flux = weight * u / 2
        boundary = lapse_cube(1.0, area, volume, hidden)
        crossings += flux * boundary ** (2 / 3)
        y = 1 - u**2 + u**2 * points**2
        local = lapse_cube(y, area, volume, hidden)
        assert np.min(local) > 0
        mean = weights @ local / 2
        mark += flux * (2 * u / 4) * mean
        wrong += flux * mean
    return dict(
        inward=float(crossings),
        sampled=float(mark),
        unweighted_per_hit=float(4 * wrong),
    )


def report():
    source = json.loads(SOURCE.read_text())
    k = 3 * log(3) / 10
    slopes = {}
    for arm in ["opposite", "GHI_only", "BFA_only"]:
        g, b = map(F, source["trials"][arm]["switch_slopes"])
        slopes[arm] = [k * float(g), k * float(b)]
    cases = {
        "blank": (0, 0, 0),
        "fixed_volume": (0.2, 0, 0),
        "fixed_area": (0, 0.2, 0),
        "hidden": (0, 0, 0.5),
    }
    return dict(
        scope="Conditional survey controls only. Source slopes use the two-class register.",
        manifest=source["manifest_sha256"],
        unresolved_nats_per_dial=slopes,
        controls={
            name: dict(coefficients=args, **launch(*args))
            for name, args in cases.items()
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
