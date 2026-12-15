"""Ballistic angle and transverse shape over a single outward static track."""

from math import sqrt
import json
from pathlib import Path

from scipy.integrate import quad

OUT = Path(__file__).with_suffix(".json")


def band(u, v, launch_sine=0.5):
    if not (0 < u < v < 1 and 0 < launch_sine < 1):
        raise ValueError(
            "Use increasing static radii and a strictly oblique outward ray"
        )
    b = u * launch_sine / sqrt(1 - u**2)

    def z(r):
        return sqrt((1 + b * b) * r * r - b * b)

    zu, h = z(u), z(v)
    lam = 1 / (zu * h)

    def kernels(r):
        """D and spatial weights for landing, then H, D and spatial weights for shape."""
        f = 1 - r * r
        t = z(r)
        p = (t - zu) * (h - t) / ((1 + b * b) * t * (h - zu))
        dp = (zu * h / t**2 - 1) * r / (t * (h - zu))
        g = (dp + r * (p + lam) / f) / r**3
        k = (p + lam) / (r * r * f**2) - g * (1 - 2 * r * r) / f
        remaining = (1 / t - 1 / h) / (1 + b * b)
        return (
            remaining / (r * r * f),
            2 * remaining / f**2 - 1 / (r * r * f * t),
            6 * p / r,
            g,
            k,
        )

    return b, lam, kernels


def readings(u, v, launch_sine, m, h, landing, rate, shear):
    """Predict two weighted D means without measuring a released probe."""
    b, lam, fn = band(u, v, launch_sine)

    def w(index, profile=lambda _r: 1):
        return quad(lambda r: fn(r)[index] * profile(r), u, v)[0]

    angle = landing / b + w(1, m)
    shape = shear / b**2 + lam * rate + w(4, m)
    return dict(
        measured_shape=shear,
        shape_from_local_H=b**2 * w(2, h),
        D_from_landing=angle / w(0),
        D_from_shape=shape / w(3),
        inward_from_landing=angle / w(0, lambda x: x * x),
        inward_from_shape=shape / w(3, lambda x: x * x),
    )


def controls(u, v, sine):
    """First-order software targets, static unit coefficient M with reference subtracted."""
    b, lam, fn = band(u, v, sine)

    def w(index, profile=lambda _r: 1):
        return quad(lambda r: fn(r)[index] * profile(r), u, v)[0]

    rate = 1 / (u * (1 - u * u)) - 1 / (v * (1 - v * v))
    landing = b * (w(0) - w(1))
    shear = b * b * w(2, lambda x: 1 / x**3)

    def common(_x):
        return 1

    def target(x):
        return 1 / x**3

    # An optically isotropic metric can still have the same entire spatial
    # response m and the same endpoint rate. Its radial lapse is different.
    c = 2 * (1 / u - 1 / v) / (1 / sqrt(1 - v * v) - 1 / sqrt(1 - u * u))

    def iso(r):
        return 1 + c * r**3 / sqrt(1 - r * r) - 2 * (1 - r * r)

    other = b * (w(0, iso) - w(1))
    return dict(
        rims=[u, v],
        sine=sine,
        impact=b,
        lambda_weight=lam,
        rate=rate,
        landing=landing,
        landing_isotropic=other,
        predicted=readings(u, v, sine, common, target, landing, rate, shear),
        isotropic=readings(u, v, sine, common, lambda r: 0, other, rate, 0),
        angle_error_to_D=1 / (b * w(0)),
        shape_error_to_D=1 / (b * b * w(3)),
        rate_error_to_D=lam / w(3),
    )


def two_angles():
    """Controls share the target spatial profile and permit a changed lapse."""
    u, v = 1 / 4, 1 / 2
    sines = [1 / 2, 7 / 8, 0.98]
    rows = []
    for sine in sines:
        b, _, fn = band(u, v, sine)
        moments = [
            quad(lambda r: fn(r)[0] * r**k, u, v, epsrel=1e-12, epsabs=1e-13)[0]
            for k in range(3)
        ]
        slope = b * (
            moments[0] - quad(lambda r: fn(r)[1], u, v, epsrel=1e-12, epsabs=1e-13)[0]
        )
        rows.append(
            dict(
                sine=sine,
                landing=slope,
                angle_per_D=b * moments[0],
                mean_radius=moments[1] / moments[0],
                mean_r2=moments[2] / moments[0],
            )
        )
    a, b = rows[:2]
    linear = (a["mean_r2"] - b["mean_r2"]) / (b["mean_radius"] - a["mean_radius"])
    constant = -a["mean_r2"] - linear * a["mean_radius"]
    for row in rows:
        row["linear_D_error"] = row["mean_radius"] - a["mean_radius"]
        row["quadratic_D_error"] = (
            row["mean_r2"] + linear * row["mean_radius"] + constant
        )
    return dict(
        rims=[u, v],
        linear_root=a["mean_radius"],
        quadratic=[1, linear, constant],
        launches=rows,
    )


def report():
    return dict(
        scope="Analytic controls per unit M, not measured v4 responses. Rims in unit reference horizon.",
        two_angles=two_angles(),
        bands=[
            controls(u, v, 0.5)
            for u, v in [(1 / 8, 1 / 4), (1 / 4, 1 / 2), (1 / 4, 3 / 8), (3 / 8, 1 / 2)]
        ],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
