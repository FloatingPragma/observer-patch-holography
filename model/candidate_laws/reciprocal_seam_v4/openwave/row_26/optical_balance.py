"""Separate prepared entropy slopes from conditional proper and optical targets."""

import json
from fractions import Fraction
from math import atanh, log, pi, sqrt
from pathlib import Path

from . import flag_history

OUT = Path(__file__).with_suffix(".json")


def q(r):
    return sqrt(1 - r * r)


def weights(u, v, r):
    """Absolute D error for independent absolute tolerances on m, H and ΔZ."""
    if not 0 < u <= r <= v < 1 or u == v:
        raise ValueError("Need two distinct positive rims in the static region")

    def difference(f):
        return f(v) - f(u)

    dy = difference(lambda x: 1 / q(x))
    ih = difference(lambda x: q(x) + log(x / (1 + q(x))))
    im = difference(lambda x: x / q(x) - q(x) / x)
    iz = difference(lambda x: -1 / x + 1.5 * atanh(x) + x / (2 * q(x) ** 2))
    f = r**3 / q(r)
    return dict(
        m=abs(1 - 2 * r**2) / q(r) ** 2 + f * (im + iz / dy),
        H=6 * f * ih,
        delta_Z=f / dy,
    )


def static_trial(mass, u, v, radii, missing_shear=False, extra=0.0):
    """Software controls. Exact spatial profile, two choices of beam shape."""
    dy = 1 / q(v) - 1 / q(u)
    missing = mass if missing_shear else 0.0
    c = extra + 2 * missing * (1 / u - 1 / v) / dy

    def n(r):
        return -mass / (r * q(r) ** 2) + c / q(r) + 2 * missing / r

    profile = []
    for r in radii:
        residual = c * r**3 / q(r) - 2 * missing * q(r) ** 2
        profile.append(
            dict(
                radius=r,
                m=mass,
                H=(mass - missing) / r**3,
                D=mass + residual,
                inward=(mass + residual) / r**2,
                error_weights=weights(u, v, r),
            )
        )
    return dict(clock_ratio_log_derivative=n(v) - n(u), profile=profile)


def report():
    flags = json.loads(flag_history.OUT.read_bytes())
    assert flags["manifest_sha256"] == flag_history.trials.n.reg.DIGEST
    settings = {}
    for label, changes in flags["high_minus_low"].items():
        settings[label] = {}
        for tag, record in changes.items():
            # Endpoints ±1/16. The two-record rates are affine on these drives.
            slope = 8 * Fraction(record["central_mismatch"])
            entropy = 6 * log(3) * float(slope) / 5
            settings[label][tag] = dict(
                mismatch_per_unit_dial=str(slope),
                logical_entropy_slope=entropy,
                required_eta_area_slope_at_fixed_volume=-entropy,
                required_eta_times_limit_s_delta_H_D_at_fixed_volume=entropy
                / (16 * pi),
            )
    radii = (1 / 4, 3 / 8, 1 / 2)
    args = (1, radii[0], radii[-1], radii)
    return dict(
        scope="Prepared v4 mismatch rates. Proper area and wave responses are predictions to test.",
        **{
            k: flags[k]
            for k in ("release", "run", "manifest_sha256", "holders", "roles")
        },
        source_and_required_responses=settings,
        static_band_scope="Separate analytic controls per unit M in unit de Sitter radius. No v4 geometry supplied.",
        controls=dict(
            exact=static_trial(*args),
            same_shear=static_trial(*args, extra=1.0),
            same_clock_ratio_isotropic=static_trial(*args, missing_shear=True),
        ),
        v4_proper_area=None,
        v4_proper_volume=None,
        v4_optical_shear=None,
        v4_coupling=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
