"""Minimal combined entropy test for instantaneous release on a spherical band.

Reuse only the matter calculation. All comparisons of metric responses in
this file are analytic controls. Leave absent proper readings unfilled.
"""

from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path
from . import compact_current as pulse

OUT = Path(__file__).with_suffix(".json")


def x(r):
    return 1 / sqrt(1 - r * r)


def radial(rest, plus, minus, boost=1):
    """Symmetric projection of three unit-timelike contractions."""
    return (plus + minus - 2 * (1 + boost**2) * rest) / (2 * boost**2)


def sheets(energy, rims, entropies):
    weights = [r * x(r) * s / 2 for r, s in zip(rims, entropies, strict=True)]
    out = []
    for j in range(1, len(rims)):
        u, v = rims[j - 1 : j + 1]
        delta = weights[j] - weights[j - 1]
        assert abs(delta / (x(v) - x(u)) - pi * energy) < 1e-9
        out.append(
            dict(
                u=u,
                v=v,
                weighted_entropy_difference=delta,
                source_from_caps=delta / (pi * (x(v) - x(u))),
                required_eta_times_shell_volume_if_zero_radial_term=delta,
                recorded_proper_shell_change=None,
                recorded_integrated_radial_residual=None,
            )
        )
    return out


def sample(energy, scale):
    r = 0.375
    # Test metrics specified independently by m and the lapse tilt.
    # Scale is a supplied control parameter eta. The source-free lapse term
    # can change at fixed spatial geometry. No metric is taken from the law.
    target = energy / (4 * scale)
    trials = []
    for label, m, tilt in [
        ("unchanged", 0.0, 0.0),
        ("matched", target, 0.0),
        ("reversed", target, -2 * target),
        ("tilt_only", 0.0, target),
    ]:
        # m constant. δ log(N/sqrt(F))' = tilt/(r² q²).
        dF = -2 * m / r
        q2 = 1 - r * r
        d_log_N_prime = m * (1 - 3 * r * r) / (r * q2) ** 2 + tilt / (r * r * q2)
        force = r * r * (dF * (-r / q2) + q2 * d_log_N_prime)
        pressure = dF / r**2 + 2 * (dF * (-r / q2) + q2 * d_log_N_prime) / r
        central = pi * energy - scale * 4 * pi * m
        projected = -scale * pressure
        signed = central + 2 * pi * r**3 * projected
        assert abs(signed - pi * (energy - 4 * scale * force)) < 1e-10
        trials.append(
            dict(
                control=label,
                central_residual=central,
                radial_residual=projected,
                combined=signed,
                release_r2=force,
            )
        )
    return trials


def report():
    raw = pulse.OUT.read_bytes()
    data = json.loads(raw)
    cases = []
    for name in ("wide", "narrow"):
        item = data[name]
        energy = item["energy"] / 2
        assert abs(energy - item["caps"]["static_energy"]) < 1e-10
        cases.append(
            dict(
                width=item["width"],
                energy=energy,
                caps=sheets(energy, pulse.CAPS, item["caps"]["slopes"]),
                predicted_eta_times_inward={
                    str(r): energy / (4 * r * r) for r in (0.25, 0.5)
                },
                controls_at_eta_one=sample(energy, 1),
            )
        )
    return dict(
        scope="Conditional spherical scalar. Central matter readings in the supplied field. Geometry controls are analytic.",
        source_sha256=sha256(raw).hexdigest(),
        independent_area_coefficient=None,
        physical_clock_and_radius_correspondence=None,
        radial_coverage_certificate=None,
        cases=cases,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
