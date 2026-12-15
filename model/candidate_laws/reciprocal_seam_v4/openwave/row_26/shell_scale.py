"""Vacuum shape calibration and a curvature control on the two pulse shells."""

from hashlib import sha256
import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from . import shear_gain

OUT = Path(__file__).with_suffix(".json")
SHELL = Path(__file__).with_name("shell_readout.json")
SHEAR = shear_gain.OUT
RADII = np.array([1 / 4, 3 / 8, 1 / 2])


def quadrature(points):
    """Fixed-volume Hessians per squared proper displacement, unit horizon."""
    z = points[:, 2]
    c = 5 / (16 * pi)
    norm = c * (3 * z**2 - 1) ** 2
    grad = 36 * c * z**2 * (1 - z**2)
    hess_tf = 18 * c * (1 - z**2) ** 2
    return [float(4 * pi * v.mean()) for v in (norm, grad - 2 * norm, 2 * hess_tf)]


def infer(d):
    """Estimate area price from the endpoints and reserve the middle rim."""
    inner, outer = d[0], d[-1]
    eta = (4 * outer - inner) / 3
    zeta = (inner - outer) / 72
    return [eta, zeta, eta + 6 * zeta / RADII[1] ** 2]


def test_case(energy, eta, xi):
    """Conditional response in horizon units, assuming equal weighted residuals."""
    if eta <= xi:
        raise ValueError("need a positive effective coefficient")
    mass = energy / (4 * (eta - xi))
    x = 1 / np.sqrt(1 - RADII**2)
    return dict(
        xi=xi,
        exterior_mass=mass,
        inward=(mass / RADII**2).tolist(),
        volume=(4 * pi * mass * np.diff(x)).tolist(),
    )


def tidal(t, radius=0.25, order=48):
    """Einstein-vacuum control. Spatial product of a line and sphere of curvature 3."""
    z, w = np.polynomial.legendre.leggauss(order)
    w *= 2 * pi
    u = np.sqrt(1 - z * z)
    f = 3 * z * z - 1
    a = np.sqrt(3) * u

    def volume(length):
        x = a * length
        return w @ ((np.sin(x) - x * np.cos(x)) / a**3)

    target = volume(radius)
    c = brentq(
        lambda shift: volume(radius * (1 + t * f + shift)) - target,
        -0.15,
        0.15,
        xtol=1e-14,
    )
    r = radius * (1 + t * f + c)
    v = -6 * radius * t * z * u / r
    n = np.sqrt(1 + v * v)
    dA = w * r**2 * np.sinc(a * r / pi) * n
    k1 = (1 + 2 * v * v + 6 * radius * t * (2 * z * z - 1) / r) / (r * n**3)
    k2 = np.sqrt(3) * (u - v * z) / (np.tan(a * r) * n)
    weyl = 3 * ((z + u * v) / n) ** 2 - 1
    return dict(
        t=t,
        offset=float(c),
        volume=float(volume(r)),
        area=float(dA.sum()),
        bending=float(dA @ ((k1 - k2) ** 2 / 2)),
        mean_square=float(dA @ ((k1 + k2) ** 2)),
        weyl=float(dA @ weyl),
    )


def report():
    shell = json.loads(SHELL.read_bytes())
    shear = json.loads(SHEAR.read_bytes())
    # These numbers illustrate the inverse and its failure mode, no fit.
    eta, zeta = 2, 1 / 96
    d = eta + 6 * zeta / RADII**2
    return dict(
        scope="Supplied blank shape and entropy alternatives, no independent volume or area reading.",
        shell_sha256=sha256(SHELL.read_bytes()).hexdigest(),
        shear_sha256=sha256(SHEAR.read_bytes()).hexdigest(),
        guide_first_contact=shear["scalar_windows"][0]["one_step"],
        quadrature_columns=["norm", "area_second", "radius_squared_bending_second"],
        twelve=quadrature(shear_gain.vertices()),
        axes=quadrature(np.eye(3)),
        control=dict(
            radii=RADII.tolist(),
            blank=d.tolist(),
            inferred=infer(d),
            tidal=[tidal(t) for t in (-0.05, 0.05)],
            pulses=[
                [test_case(p["energy_from_stress"], eta, xi) for xi in (0, 1)]
                for p in shell["predictions"]
            ],
        ),
        measured_boundary_entropy=None,
        inferred_gravity=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
