"""Common static cap weight for curvature and stress on a round reference."""

from hashlib import sha256
import json
from math import asin, cos, pi, sin, sqrt
from pathlib import Path

from scipy.integrate import quad

from . import cap_stationarity

OUT = Path(__file__).with_suffix(".json")


def weight(length, a, mean):
    """Integrate f times the spherical mean in the unperturbed proper volume."""
    if not 0 < a < length:
        raise ValueError("The areal rim must lie strictly inside the horizon")
    n = sqrt(1 - (a / length) ** 2)

    def radial(chi):
        r = length * sin(chi)
        f = (a - r) * (a + r) / (a * (cos(chi) + n))
        return 4 * pi * length * r**2 * f * mean(r)

    return quad(radial, 0, asin(a / length), epsabs=0, epsrel=2e-12)[0]


def trim(length, a, entropy, slope, dvolume):
    """Fixed-area survey. Physical volume units here, not dimensionless v."""
    n = sqrt(1 - (a / length) ** 2)
    return entropy - slope * dvolume, -2 * n * dvolume / a


def report():
    raw = cap_stationarity.OUT.read_bytes()
    src = json.loads(raw)
    # beta is the entropy response per dimensionless v at fixed area.
    # The conditional comparison returns beta*Z/(8*pi*L*q), not Z.
    records = src["source"]
    gains = []
    for x in [0.1, 0.5, 2 ** (-0.5), 0.9, 0.99]:
        gain = weight(1, x, lambda r: 1)
        gains.append(
            [round(x, 12), round(gain, 12), round(gain / (4 * pi * x**4 / 15), 12)]
        )
    return dict(
        manifest_sha256=src["manifest_sha256"],
        cap_stationarity_sha256=sha256(raw).hexdigest(),
        conditional_beta_Z_over_8piLq=records,
        measured_curvature=None,
        measured_stress=None,
        controls_columns=[
            "a_over_L",
            "constant_gain_over_L4",
            "ratio_to_flat_at_same_areal_radius",
        ],
        geometric_controls=gains,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
