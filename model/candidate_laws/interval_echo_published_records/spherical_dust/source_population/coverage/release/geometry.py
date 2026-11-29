"""One radially stratified dust body, read in its vacuum gaps after calorimetry."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
import math

from .... import exterior_reader as meter
from .transport import HERE

TICK = Q(1, 2**44)
DURATION = Q(1, 4)


def shell_mass(radius, weights):
    if radius < 0:
        raise ValueError("negative areal radius")
    total = weights[0] * min(radius / 4, 1) ** 3
    for j, added in enumerate(weights[1:], 1):
        u = min(1, max(0, (radius - (10 * j + 3)) / 2))
        total += added * u * u * (3 - 2 * u)
    return total


def shell_radius(x, t, weights):
    if x == 0:
        return 0
    return (x**1.5 - 1.5 * math.sqrt(2 * shell_mass(x, weights)) * t) ** (2 / 3)


def reads(a, b, optical_mass, falling_mass):
    _, inner = meter.stationary(a, optical_mass)
    _, outer = meter.stationary(b, optical_mass)
    launch = Q(1, 4)
    arrivals = []
    for issue, frequency in ((0, 1.0), (float(launch) / inner, 3.0)):
        t, _ = meter.light(optical_mass, a, b, frequency, 48, launch_time=issue)
        arrivals.append(round(outer * t / float(TICK)))

    # Advance the displacement in proper time to retain sub-tick radial changes.
    # A second massive Hamiltonian integrator checks each endpoint independently.
    def acceleration(_, pair):
        displacement, speed = pair
        return speed, -falling_mass / (a + displacement) ** 2

    scale = a / 2
    radii = []
    for duration in (DURATION, DURATION / 2):
        loss, _ = meter.rk4(acceleration, 0, float(duration), 32, (0.0, 0.0))
        r, _, _ = meter.released(falling_mass / scale, 3, float(duration) / scale, 64)
        assert abs((r * scale - a) - loss) < 3e-11
        radii.append(int(a / TICK) + round(loss / float(TICK)))
    return dict(
        inner_radius=a,
        outer_radius=b,
        emission_ticks=[0, int(launch / TICK)],
        reception_ticks=arrivals,
        release_radius_ticks=radii,
    )


def reduce(record):
    a, b = map(Q, (record["inner_radius"], record["outer_radius"]))
    emitted, received = record["emission_ticks"], record["reception_ticks"]
    k2 = Q(emitted[1] - emitted[0], received[1] - received[0]) ** 2
    optical = (1 - k2) / (2 * (1 / a - k2 / b))
    intervals = []
    for rad, dt in zip(
        record["release_radius_ticks"], (DURATION, DURATION / 2), strict=True
    ):
        losses = [max(Q(0), a - rad * TICK + side * TICK) for side in (-1, 1)]
        estimates = []
        for loss in losses:
            w = math.sqrt(float(loss / a))
            angle = math.asin(w) + w * math.sqrt(1 - w * w)
            estimates.append(float(a**3 / (2 * dt**2)) * angle**2)
        intervals.append(estimates)
    lo = max(pair[0] for pair in intervals)
    hi = min(pair[1] for pair in intervals)
    assert lo <= hi
    return [float(optical), (lo + hi) / 2]


def frame(weights):
    rows = []
    for j in range(len(weights)):
        a = 10 * j + 8
        b = a + 0.5
        mu = sum(weights[: j + 1])
        assert (
            abs(mu - shell_mass(a, weights)) < 1e-12
            and abs(mu - shell_mass(b, weights)) < 1e-12
        )
        # Both stations and the released body's entire short path stay in this
        # vacuum through the last scheduled reception, while surrounding matter falls.
        inner_edge = 4 if j == 0 else 10 * j + 5
        assert inner_edge < a - 1 and shell_radius(inner_edge, 1, weights) < a - 1
        if j + 1 < len(weights):
            assert shell_radius(10 * (j + 1) + 3, 1, weights) > b
        rec = reads(a, b, mu, mu)
        m = reduce(rec)
        arrival_rate = meter.stationary(b, mu)[1]
        assert rec["reception_ticks"][-1] * float(TICK) / arrival_rate < 1
        assert 0 <= mu < 0.6 and max(abs(x - mu) for x in m) < 3e-7
        rows.append(dict(source=mu, readings=m, raw=rec))
    return rows


def run(write):
    p = HERE / "transport.json"
    arc = json.loads(p.read_text())
    material = arc["panels"]["80/8"]
    record = material["readings"]["12"]
    ordinary_energy = 24 * 8 + Q(material["degrees"][0], 2)
    # One sharp double alone calibrates the energy unit and both instruments.
    cal = reads(8, 8.5, 0.25, 0.25)
    gains = reduce(cal)
    assert max(abs(x - 0.25) for x in gains) < 3e-7
    arms = {}
    for orient, bank in record["arms"].items():
        arms[orient] = {}
        for coverage, obs in bank.items():
            weights = [float(0.25 * max(0, e) / ordinary_energy) for e in obs["energy"]]
            arms[orient][coverage] = frame(weights)
    altered = []
    for dense, sparse in zip(
        arms["reversed"]["dense"], arms["reversed"]["sparse"], strict=True
    ):
        raw = reads(
            dense["raw"]["inner_radius"],
            dense["raw"]["outer_radius"],
            dense["source"],
            sparse["source"],
        )
        altered.append(dict(raw=raw, readings=reduce(raw)))
    assert abs(altered[-1]["readings"][0] - altered[-1]["readings"][1]) > 0.004
    data = dict(
        input_sha256=sha256(p.read_bytes()).hexdigest(),
        native_energy_per_ordinary_unit=str(ordinary_energy),
        ordinary_calibration=cal,
        ordinary_gains=gains,
        tick=str(TICK),
        arms=arms,
        ordinary_optics_control=altered,
    )
    dest = HERE / "geometry.json"
    if write:
        dest.write_text(json.dumps(data, indent=1) + "\n")
    else:
        meter.check_archive(data, json.loads(dest.read_text()))
    diff = [
        [s - d for s, d in zip(x["readings"], y["readings"], strict=True)]
        for x, y in zip(
            arms["reversed"]["sparse"], arms["reversed"]["dense"], strict=True
        )
    ]
    print(
        "Reversed mount, sparse minus dense, innermost and outermost gaps",
        diff[0],
        diff[-1],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args().write)
