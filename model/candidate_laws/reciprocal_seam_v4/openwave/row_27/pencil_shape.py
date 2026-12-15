"""Angle-only test for a change outside the blank optical conformal class."""

from hashlib import sha256
import json
from math import asin, atanh, log, pi, sin, sqrt, tan
from pathlib import Path

from scipy.integrate import quad

from ..row_26 import shell_readout

OUT = Path(__file__).with_suffix(".json")
SINES = (1 / 3, 1 / 2)
X, Y = 4, 2  # inverse areal radii


def blank_phi(s, x=X, y=Y):
    h = sqrt(1 + (x * x - 1) / (s * s))
    return asin(x / h) - asin(y / h)


def slopes():
    """Differentiate in mass on the blank. Use the exact polar fan solution."""

    def fan(s):
        return 2 * (X + Y) * tan(blank_phi(s) / 2) ** 2

    k2 = (Y * Y - 1) / (X * X - 1)

    def transfer(angle):
        s = sin(angle)
        return fan(s) / (s * sqrt(1 - k2 * s * s))

    return fan(SINES[0]), fan(SINES[1]), quad(transfer, *map(asin, SINES))[0]


def reading(phi1, phi2, beta2):
    """Two calibrated landings and one outward bearing, in radians."""
    k = sin(beta2) / SINES[1]
    if not 0 < k < 1 or not 0 < phi1 < phi2 < pi or not 0 < beta2 < pi / 2:
        raise ValueError("Require direct outward shots with decreasing sine.")

    def b(phi, s):
        return log(tan(phi / 2)) + atanh(sqrt((1 - s * s) / (1 - k * k * s * s)))

    return b(phi2, SINES[1]) - b(phi1, SINES[0])


def shots(mu, x=X, y=Y):
    """Synthetic spherical rays. The two shots share the same rims."""

    def f(r):
        return r * r - 1 - 2 * mu * r**3

    k = sqrt(f(y) / f(x))

    def phi(s):
        return quad(lambda r: 1 / sqrt(f(x) / s**2 - f(r)), y, x)[0]

    return phi(SINES[0]), phi(SINES[1]), asin(k * SINES[1])


def report():
    raw = shell_readout.OUT.read_bytes()
    a, b, h = slopes()
    forecasts = []
    for row in json.loads(raw)["predictions"]:
        gain = row["energy_from_stress"] / 4
        forecasts.append(
            dict(
                width=row["width"],
                eta_pencil=[gain * a, gain * b],
                eta_contrast=gain * h,
                eta_log_spacing=gain * (8 / 5),
            )
        )

    def check(*args):
        p1, p2, b2 = shots(*args)
        return dict(phi1=p1, phi2=p2, beta2=b2, contrast=reading(p1, p2, b2))

    return dict(
        scope="Synthetic direct rays in a stationary spherical band. No v4 angle measurements.",
        source_sha256=sha256(raw).hexdigest(),
        launch_sines=SINES,
        slopes_per_mass=[a, b, h],
        contrast_per_log_spacing=h * (5 / 8),
        predictions=forecasts,
        blank=check(0),
        changed_optical_stations_in_blank=check(0, 4.4, 1.9),
        mass_1e_4=check(1e-4),
        negative_control=check(-1e-4),
        measured_contrast=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
