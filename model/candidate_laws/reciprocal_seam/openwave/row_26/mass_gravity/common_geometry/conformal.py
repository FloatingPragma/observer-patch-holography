"""Exact light, clock and free-return controls on a stipulated static conformal strip."""

import argparse
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent


def require_zero(expression):
    if sp.simplify(sp.trigsimp(expression)) != 0:
        raise ValueError(f"Geometric identity failed: {expression}")


def measure():
    x, t = sp.symbols("x t", real=True)
    k = sp.symbols("k", positive=True)
    quadratic = 1 - k * x * (1 - x)
    middle = sp.Rational(1, 2)

    # For an initially resting massive probe, the static Killing energy is
    # one in this normalization. Null rays have |dx/dt|=1 in all arms.
    position = (1 - sp.cos(sp.sqrt(k) * t)) / 2
    speed = sp.diff(position, t)
    require_zero(position.subs(t, 0))
    require_zero(speed.subs(t, 0))
    require_zero(speed**2 - (1 - quadratic.subs(x, position)))
    require_zero(sp.diff(speed, t) + sp.diff(quadratic, x).subs(x, position) / 2)

    # This additional arm preserves all three stationary clock rates while
    # changing the local force on a freely released body.
    shapes = dict(
        flat=sp.Integer(1),
        quadratic=quadratic.subs(k, 1),
        cubic=quadratic.subs(k, 1) + x * (x - 1) * (x - middle),
    )
    readings = {}
    for name, factor in shapes.items():
        extrema = [0, 1] + [p for p in sp.solve(sp.diff(factor, x), x) if 0 < p < 1]
        if not all(factor.subs(x, p) > 0 for p in extrema):
            raise ValueError("Conformal factor must be positive over the whole strip")
        rates = [sp.sqrt(factor.subs(x, p)) for p in (0, middle, 1)]
        # Range reconstructed by the far station B has sign opposite to x.
        accel = sp.diff(factor, x).subs(x, 0) / 2
        readings[name] = dict(
            metric_factor=str(factor),
            clock_rates_A_mid_B=list(map(str, rates)),
            stationary_AB_radar_round_trip="2",
            released_range_second_derivative_B=str(accel),
        )

    # The midpoint hand in the quadratic family fixes k without using a drop.
    k_from_clock = 4 * (1 - shapes["quadratic"].subs(x, middle))
    require_zero(k_from_clock - 1)
    reflect_time = sp.pi / 3
    hit = sp.simplify(position.subs({k: k_from_clock, t: reflect_time}))
    emit = reflect_time - (1 - hit)
    receive = reflect_time + (1 - hit)
    require_zero(hit - sp.Rational(1, 4))
    require_zero((emit + receive) / 2 - reflect_time)
    require_zero((emit + 2) - receive - sp.Rational(1, 2))
    return dict(
        domain="Supplied positive static conformal metrics on 0 ≤ x ≤ 1, c=1. No native source amplitude assigned.",
        arms=readings,
        same_launch_test=dict(
            midpoint_inferred_quadratic_strength=str(k_from_clock),
            B_emits=str(emit),
            quadratic_reflection=str(reflect_time),
            B_receives_quadratic=str(receive),
            B_receives_flat=str(emit + 2),
            quadratic_minus_flat_round_trip="-1/2",
        ),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    output = json.dumps(measure(), indent=2, ensure_ascii=False) + "\n"
    path = HERE / "conformal.json"
    if args.write:
        path.write_text(output)
    elif path.read_text() != output:
        raise SystemExit("Conformal control changed")
    print("Verified causal cones, clock readings, free-probe equation and held return.")
