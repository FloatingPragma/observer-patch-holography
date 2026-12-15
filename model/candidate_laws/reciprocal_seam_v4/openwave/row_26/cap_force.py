"""Three finite caps. Conditional exterior coefficient from two adjacent means."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad

OUT = Path(__file__).with_suffix(".json")
RADII = np.array([0.25, 0.375, 0.5])
ETA = 1.0
K = 0.04


def lapse(r, L=1.0):
    return np.sqrt((1 - r / L) * (1 + r / L))


def area_means(radii, L, darea):
    """Adjacent averages of -r delta F/2, avoiding subtraction of nearly equal lapses."""
    a, b = radii[:-1], radii[1:]
    u, v = lapse(a, L), lapse(b, L)
    return (
        (u + v)
        * (v * a * darea[:-1] - u * b * darea[1:])
        / (8 * pi * (b - a) * (b + a))
    )


def errors(radii, L, eta, eps):
    """Absolute uncertainties in nats in the combined calibrated cap identity."""
    a, b = radii[:-1], radii[1:]
    u, v = lapse(a, L), lapse(b, L)
    return (
        (u + v)
        * (v * a * eps[:-1] + u * b * eps[1:])
        / (8 * pi * eta * (b - a) * (b + a))
    )


def trial(core=0.125, power=0, L=1.0, eta=ETA, K0=K, radii=RADII):
    """Round compact benchmark. These are control inputs, not inferred material."""
    assert 0 < core < min(radii) < max(radii) < L and np.all(np.diff(radii) > 0)
    assert eta > 0 and power >= 0

    def density(r):
        return K0 * (power + 3) / (4 * pi * core**3) * (r / core) ** power

    def mu(r):
        return K0 / (4 * eta) * min((r / core) ** (3 + power), 1.0)

    # Compare the independent matter integral against the change of the radial proper length.
    def cap(a):
        q = sqrt(1 - (a / L) ** 2)

        def matter(r):
            v = sqrt(1 - (r / L) ** 2)
            f = (a - r) * (a + r) / (a * (v + q))
            return 2 * pi * f * density(r) * 4 * pi * r * r / v

        s = quad(matter, 0, core, epsabs=1e-14, epsrel=1e-13)[0]
        dv = quad(
            lambda r: 4 * pi * r * mu(r) / (1 - (r / L) ** 2) ** 1.5,
            0,
            a,
            points=[core],
            epsabs=1e-14,
            epsrel=1e-13,
        )[0]
        return s, -2 * q / a * dv

    ds, da = np.array([cap(r) for r in radii]).T
    eps = np.full(len(radii), 1e-6)
    return dict(
        core=core,
        power=power,
        integrated_proper=quad(
            lambda r: density(r) * 4 * pi * r**2 / lapse(r, L), 0, core
        )[0],
        entropy=ds,
        area=da,
        means=area_means(radii, L, da),
        from_entropy=area_means(radii, L, -ds / eta),
        tolerance=errors(radii, L, eta, eps),
    )


def report():
    def round_control(d):
        return {
            k: (
                np.round(v, 13).tolist()
                if isinstance(v, np.ndarray)
                else round(float(v), 13)
            )
            for k, v in d.items()
        }

    return dict(
        scope="geometric controls, not observed on the guide",
        horizon=1.0,
        eta=ETA,
        K=K,
        radii=RADII.tolist(),
        control_mass=K / (4 * ETA),
        controls=[round_control(trial(r, n)) for r, n in ((0.125, 0), (0.2, 2))],
        tolerance_nats=1e-6,
        initial_acceleration=np.round(-K / (4 * ETA * RADII**2), 12).tolist(),
        v4_measured_response=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
