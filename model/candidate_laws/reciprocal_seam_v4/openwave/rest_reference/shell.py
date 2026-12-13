"""A finite opposite-energy test and an exact nonlinear shell for the two bands."""

from cmath import phase, exp
from hashlib import sha256
import json
from math import asin, pi, sin, sqrt
from pathlib import Path

from . import force, local_force
from ...research.free_records.box import cli

EPS = 1e-5


def angle_error(z, eps):
    radius = 2 * sqrt(2) * eps
    if abs(z) <= radius:
        raise ValueError("Unresolved coherence")
    return asin(radius / abs(z))


def current(mode):
    a, b = mode["right"]
    weight = sum(mode["launch"][:2])
    return b - a, weight


def motion(row, eps):
    # Cell phase from the impulse, current from a matched balanced release.
    z = force.cross(row["translation"])
    k, dk = phase(z), angle_error(z, eps)
    j, weight = current(row["mode_checks"][0])
    e = 2 * eps
    if not (dk < abs(k) < pi - dk and min(abs(j), weight) > e):
        raise ValueError("Need a resolved phase, mode current and incident weight")
    return dict(
        offset=row["offset"],
        cell_phase=k,
        phase_error=dk,
        current=j,
        incident=weight,
        velocity=j / weight,
        X=[1 / (abs(k) + dk) ** 2, 1 / (abs(k) - dk) ** 2],
        Y=[((weight - e) / (abs(j) + e)) ** 2, ((weight + e) / (abs(j) - e)) ** 2],
    )


def gap(sharp, eps):
    z = [force.cross(row["projections"]) for row in sharp]
    angle = abs(phase(z[2] / z[0]))
    err = angle_error(z[0], eps) + angle_error(z[2], eps)
    if angle <= err:
        raise ValueError("Unresolved stationary separation")
    return dict(wrapped=angle, error=err, rest_minimum=(angle - err) / 2)


def slopes(slow, fast):
    dx = slow["X"][0] - fast["X"][1]
    dy = slow["Y"][1] - fast["Y"][0]
    if dx <= 0 or slow["Y"][0] <= fast["Y"][1]:
        raise ValueError("Require separated nonzero phases with decreasing Y")
    lower = (slow["Y"][0] - fast["Y"][1]) / (slow["X"][1] - fast["X"][0])
    return [lower, dy / dx]


def compare(slow, fast, rest):
    """Feasibility test allowing both positive mass and speed scale to float."""
    m2 = slopes(slow, fast)[1]
    low = fast["Y"][0] - m2 * fast["X"][1]
    high = sqrt(m2) / rest["rest_minimum"]
    return dict(
        maximum_mass=sqrt(m2),
        current_lower_inverse_speed_squared=low,
        gap_upper_inverse_speed_squared=high,
        excluded=low > high,
    )


def beat(mode):
    values = []
    for bank in mode["beat"]["probes"]:
        z = sum(
            w * norm * prob / 4
            for w, (norm, prob) in zip((1, -1, -1j, 1j), bank, strict=True)
        )
        values.append(z)
    return -phase(values[1] / values[0])


def lattice(sharp, trials):
    # Reconstruct g from the first count, and M independently from locations.
    home, first, last = sharp
    ratio = force.cross(first["projections"]) / force.cross(home["projections"])
    g = -phase(ratio) / 2
    assert 0 < g < pi / 2
    p = last["location"]
    m = 2 * (p[2] / p[4]) ** 0.25
    rows = []
    for row in trials:
        k = phase(force.cross(row["translation"]))
        a, b = row["mode_checks"]
        w, partner = beat(a), beat(b)
        assert abs(exp(1j * (w + partner - 4 * g)) - 1) < 1e-12
        e = pi - 2 * g + w
        momentum = 2 * sin(k / 2)
        energy = 2 * sin(e / 2) / sin(g)
        assert abs(energy**2 - momentum**2 - m**2) < 1e-11
        for sign, mode in [(1, a), (-1, b)]:
            j, weight = current(mode)
            assert abs(j / weight - sign * momentum / energy) < 1e-12
        rows.append(
            dict(
                offset=row["offset"],
                lower_phase=w,
                upper_phase=partner,
                shifted_phase=e,
                sine_momentum=momentum,
                sine_energy=energy,
                predicted_velocity=momentum / energy,
            )
        )
    return dict(first_count_g=g, sharp_mass=m, records=rows)


def read(mounted=False):
    raw = [
        Path(mod.__file__).with_suffix(".json").read_bytes()
        for mod in (force, local_force)
    ]
    extended, local = map(json.loads, raw)
    chart = force.wiring(mounted)
    assert all(extended[k] == local[k] == v for k, v in chart.items())
    assert extended["calibration_sha256"] == local["calibration_sha256"]
    sharp = local["native"]["sharp"][0]
    rest = gap(sharp, EPS)
    rows = {r["offset"]: motion(r, EPS) for r in extended["trials"]}
    bounds = [compare(rows[2 * s], rows[3 * s], rest) for s in (1, -1)]
    assert all(row["excluded"] for row in bounds)
    weak = compare(rows[1], rows[2], rest)
    assert not weak["excluded"]
    fine = [motion(r, 1e-6) for r in extended["trials"] if r["offset"] > 0]
    assert [x["offset"] for x in fine] == [1, 2, 3]
    a, b, c = fine
    assert slopes(a, b)[0] > slopes(b, c)[1]
    return dict(
        release=local["release"],
        manifest=chart["manifest"],
        seed=chart["seed"],
        holders=chart["holders"],
        force_sha256=sha256(raw[0]).hexdigest(),
        local_force_sha256=sha256(raw[1]).hexdigest(),
        probability_error=EPS,
        stationary=rest,
        currents=list(rows.values()),
        offsets_2_3_and_reversed=bounds,
        offsets_1_2=weak,
        one_branch=dict(
            probability_error=1e-6,
            mass_squared_1_2=slopes(a, b),
            mass_squared_2_3=slopes(b, c),
        ),
        native_shell=lattice(sharp, extended["trials"]),
        changed_contact_shell=lattice(
            local["changed_contact"]["sharp"][0], [extended["control"]]
        ),
    )


if __name__ == "__main__":
    cli(read, __file__)
