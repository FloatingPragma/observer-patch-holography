"""Necessary bounds under the comoving optical assumptions in BOUNDS.md."""

import json
from math import asin, atan, isclose, pi, sin
from pathlib import Path

HERE = Path(__file__).parent
A, U, B, C = pi / 3, 2 * pi / 5, 3 * pi / 5, pi - atan(2) / 2
SEED = 202612914


def distance(theta, rho):
    return 2 * asin(rho * sin(theta / 2))


def gap(rho):
    return 2 * (distance(C, rho) - distance(U, rho)) - distance(B, rho)


def bracket():
    """Bisect the unique strictly positive zero. See the ratio proof."""
    lo, hi = 0.5, 1.0
    if not gap(lo) < 0 < gap(hi):
        raise ValueError("root outside initial bracket")
    while hi - lo > 1e-10:
        mid = (lo + hi) / 2
        if gap(mid) > 0:
            hi = mid
        else:
            lo = mid
    return lo, hi


def witnesses(repeat, compose):
    # Use the home-matched series for both comparisons on the same preparation.
    if repeat["thresholds"] != compose["levels"] or repeat["thresholds"][:2] != [
        1e-10,
        1e-12,
    ]:
        raise ValueError("unexpected threshold order")
    group = repeat["addressed"]
    trials = {
        (p["w"], p["e"], p["sign"]): p for p in group["trials"] if p["seed"] == SEED
    }

    def arrival(key, vertex, t):
        p = trials[key]
        (row,) = [r for r in p["vertices"] if r[0] == vertex]
        _, other, _, primary, fine, _ = row
        if (
            not p["prepared"]
            or p["matched_writes"] <= t
            or (other is not None and other <= t)
        ):
            raise ValueError("unprepared, censored or competing input")
        if (primary, fine) != (t, t):
            raise ValueError("changed timing window")

    for sign in [-1, 1]:
        for v, t in [(12, 2), (13, 3), (11, 5)]:
            arrival((0, 43, sign), v, t)
    strict = group["by_seed"][str(SEED)]["strict"]
    edge, near, far = strict["first_pair"]
    third, middle = strict["first_B"]
    arrival((2, edge, 0), near, 4)
    arrival((2, edge, 0), far, 7)
    arrival((3, third, 0), middle, 6)
    (pulse,) = [r for r in compose["screen"] if r["seed"] == SEED and r["e"] == 78]
    angle = pulse["separation"][pulse["changes"].index(105)]
    if not isclose(angle, 60) or pulse["far"] != [105] or pulse["far_close"][0] <= 1:
        raise ValueError("missing fifth-write transfer")
    return dict(
        seed=SEED,
        write2=[edge, near, far],
        write3=[third, middle],
        write5_min_degrees=angle,
    )


def report():
    facts = witnesses(
        *(
            json.loads((HERE / f"{name}.json").read_bytes())
            for name in ("repeat", "compose")
        )
    )
    lo, hi = bracket()
    return dict(
        addressed=facts,
        flat_ratio=2 * (sin(C / 2) - sin(U / 2)) / sin(B / 2),
        rho_root_bracket=[lo, hi],
        conditional_mean_G_times_period_squared_lower_2_6=3
        * (distance(B, lo) / 4) ** 2,
        if_same_sample_deadline=dict(
            mean_G_times_period_squared_lower_3_4=3 * distance(A, lo) ** 2,
            weighted_speed_upper_3_4=(C - B) / A,
        ),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
