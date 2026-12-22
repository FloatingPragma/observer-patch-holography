"""Check the distinct long-prism carrier family and its local clock calibrations."""

import argparse
from hashlib import sha256
import json
from math import atan, ceil, cos, floor, pi, sin, sqrt, tan

import numpy as np
from scipy.linalg import eigh_tridiagonal

from model.executable_model.carrier import CELL_SEAMS, Carrier

from . import acquire as source
from . import read


SCALES = (1, 2, 4, 8)
REFERENCE_ANGLE = 1 / 8
GAP_SCALE = 1 / 16
REFERENCE_PORTS = (2, 3, 6, 8)
RECEIPT = source.HERE / "refinement.json"


def prism(dimers):
    """Place the electrical word on adjacent cells of a two-ring prism."""
    ring = max(4, ceil((dimers + 3) / 2))
    ports = 12 * 2 * ring

    def cell_address(cell, port):
        return 12 * cell + port

    seams = [
        (cell_address(cell, left), cell_address(cell, right))
        for cell in range(2 * ring)
        for left, right in CELL_SEAMS
    ]
    for layer in (0, ring):
        seams.extend(
            (
                cell_address(layer + position, 8),
                cell_address(layer + (position + 1) % ring, 2),
            )
            for position in range(ring)
        )
    seams.extend(
        (cell_address(position, 0), cell_address(ring + position, 0))
        for position in range(ring)
    )
    carrier = Carrier("electrical prism", ports, seams)
    a, u, v, b = REFERENCE_PORTS
    route = []
    for position in range(ring - 1):
        route.extend((cell_address(position, b), cell_address(position + 1, a)))
        if position + 1 < ring - 1:
            route.extend((cell_address(position + 1, u), cell_address(position + 1, v)))
    route = tuple(route[: 2 * dimers])
    assert len(set(route)) == len(route) == 2 * dimers
    assert all(
        right in carrier.neighbours[left]
        for left, right in zip(route[:-1], route[1:], strict=True)
    )
    degrees = tuple(int(carrier.degree[i]) for i in route)
    assert degrees == ((6, 6, 5, 5) * dimers)[: 2 * dimers]
    assert len({i for seam in carrier.external for i in seam}) == 2 * len(
        carrier.external
    )
    return carrier, route, degrees


def clock_period(duty):
    a, inter, _, _ = source.energy_audit.calendar(duty)
    j = 0.5
    private = source.verify.private(5, 2)
    nu = sqrt((private / 2) ** 2 + j**2)
    alpha = atan((private / (2 * nu)) * tan(nu * inter / 4))
    return a + inter + 4 * (pi - 2 * alpha) / private + 2 * pi


def coefficients(scale):
    gap = GAP_SCALE / scale
    b = REFERENCE_ANGLE - gap
    time = clock_period(1 - 0.5 / scale)
    v = sin(REFERENCE_ANGLE) * sin(b)
    return gap, b, time, v


def bounds(scale):
    gap, _, _, _ = coefficients(scale)
    critical = clock_period(1)
    v0 = sin(REFERENCE_ANGLE) ** 2
    tau0 = REFERENCE_ANGLE / source.verify.UNLIKE_COST
    rho_bound = (0.5 * tau0 / 4) ** 2
    clock_drift = (gap / source.verify.UNLIKE_COST) * rho_bound / (1 - rho_bound)
    mass_drift = 2 * GAP_SCALE**2 * clock_drift / critical**3
    speed_drift = (
        sin(REFERENCE_ANGLE) * gap + v0 * gap**2 / (6 - gap**2)
    ) / critical**2 + 2 * v0 * clock_drift / critical**3
    return clock_drift, mass_drift, speed_drift


def check_open_operator(angle_a, angle_b, v):
    n = 5
    r = source.recurrence.heisenberg(n, angle_a, angle_b)
    gauge = np.repeat((-1.0) ** np.arange(n), 2)
    pair = (r + r.T) * gauge[:, None] * gauge
    off = np.full(n - 1, v)
    base = (
        2 * cos(angle_a) * cos(angle_b) * np.eye(n) + np.diag(off, 1) + np.diag(off, -1)
    )
    expected = np.kron(base, np.eye(2))
    left = np.array(((2 * cos(angle_a), -sin(angle_a)), (-sin(angle_a), 0)))
    right = 2 * cos(angle_a) * np.eye(2) - left
    expected[:2, :2] += (1 - cos(angle_b)) * left
    expected[-2:, -2:] += (1 - cos(angle_b)) * right
    np.testing.assert_allclose(pair, expected, rtol=0, atol=3e-15)


def ordinary_wave_numbers(n, scale, angle_a, angle_b, v):
    plus = (1 + cos(angle_a)) * (1 - cos(angle_b)) / v
    minus = (cos(angle_a) - 1) * (1 - cos(angle_b)) / v
    assert -1 < minus < 0 < plus < 1
    boundary = np.zeros(n)
    boundary[0] = plus
    boundary[-1] = minus
    max_rank = floor(source.K_LIMIT * (n + 1) / (pi * scale)) + 1
    poles = eigh_tridiagonal(
        boundary,
        np.ones(n - 1),
        eigvals_only=True,
        select="i",
        select_range=(n - max_rank, n - 1),
    )[::-1]
    ordinary = np.arccos(poles / 2)
    ranks = np.arange(1, max_rank + 1)
    assert np.all(ordinary > 0)
    assert np.all((ranks - 1) * pi / (n + 1) - 1e-9 <= ordinary)
    assert np.all(ordinary <= (ranks + 1) * pi / (n + 1) + 1e-9)
    check_open_operator(angle_a, angle_b, v)
    return ordinary


def local_benches(scale, degrees, n):
    angle_a = REFERENCE_ANGLE
    gap, b, time, _ = coefficients(scale)
    panel = source.Panel(
        n, f"prism_{scale}", 1 - 0.5 / scale, source.verify.UNLIKE_COST, ()
    )
    source.column_audit(degrees, panel, source.recurrence.heisenberg(4, angle_a, b))
    rng_one = np.random.default_rng(source.SEED + 200000 + scale)
    rng_two = np.random.default_rng(source.SEED + 300000 + scale)
    bank = {
        f"{panel.key}_coupling": rng_one.multinomial(
            source.REPEATS, source.paired_rows(degrees, panel)
        ),
        f"{panel.key}_clock": rng_two.multinomial(
            source.REPEATS, source.clock_rows(degrees, panel)
        ),
    }
    observed_time, observed_a, observed_b, _ = read.clock_and_couplings(bank, panel)
    observed_gap = (observed_a - observed_b).scale(scale)
    assert observed_time.lo <= time <= observed_time.hi
    assert observed_a.lo <= angle_a <= observed_a.hi
    assert observed_b.lo <= b <= observed_b.hi
    assert observed_gap.lo <= GAP_SCALE <= observed_gap.hi
    return {
        "clock": observed_time.bounds(),
        "local_angles": [observed_a.bounds(), observed_b.bounds()],
        "macro_gap_numerator": observed_gap.bounds(),
        "phase_gap_in_raw_clock": gap / time,
        "complete_clock_and_coupling_counts": {
            key: count.tolist() for key, count in bank.items()
        },
    }


def study():
    baseline = clock_period(1)
    critical_speed = sin(REFERENCE_ANGLE) / baseline
    reference_mass = GAP_SCALE / baseline
    source_receipt = json.loads(read.RECEIPT.read_text())
    observed_speed = source_receipt["observer_units"][
        "measured_full_duty_reference_speed"
    ]
    assert observed_speed[0] <= critical_speed <= observed_speed[1]
    rows = []
    for scale in SCALES:
        n = 45 * scale**2
        carrier, _, degrees = prism(n)
        gap, b, time, v = coefficients(scale)
        clock_drift, mass_drift, speed_drift = bounds(scale)
        _, active, wait, _ = source.energy_audit.calendar(1 - 0.5 / scale)
        assert abs(time - (REFERENCE_ANGLE + active + 4 * wait + 2 * pi)) < 2e-14
        assert -2e-14 <= time - baseline <= clock_drift + 2e-14
        omega_mass = GAP_SCALE / time
        speed_sq = v * gap / (sin(gap) * time**2)
        assert abs(omega_mass**2 - reference_mass**2) <= mass_drift + 2e-14
        assert abs(speed_sq - critical_speed**2) <= speed_drift + 2e-14

        q = ordinary_wave_numbers(n, scale, REFERENCE_ANGLE, b, v)
        q = q[scale * q <= source.K_LIMIT]
        k = scale * q
        z0 = sin(gap / 2) ** 2
        z = z0 + v * np.sin(q / 2) ** 2
        omega = 2 * scale * np.arcsin(np.sqrt(z)) / time
        native_bound = (
            q**4
            * (scale / time) ** 2
            * (v / (12 * (1 - z0)) + v**2 / (8 * (1 - z) ** 2))
        )
        total_bound = mass_drift + speed_drift * k**2 + native_bound
        residual = abs(omega**2 - reference_mass**2 - critical_speed**2 * k**2)
        assert np.all(residual <= total_bound)
        bench = local_benches(scale, degrees, n)
        rows.append(
            {
                "ruler_scale": scale,
                "dimers": n,
                "carrier_cells": carrier.cells,
                "local_benches": bench,
                "clock_drift_bound": clock_drift,
                "speed_squared_drift_bound": speed_drift,
                "macro_mass_squared_drift_bound": mass_drift,
                "k_mesh_bound": 3 * pi * scale / (n + 1),
                "model_lines": [
                    {
                        "ordinary_macro_k": float(w),
                        "macro_omega": float(f),
                        "squared_reference_bound": float(t),
                    }
                    for w, f, t in zip(k, omega, total_bound, strict=True)
                ],
            }
        )
    return {
        "scope": "Local clock and angle count benches on a new prism-family design. Frequency lines follow from the exact open normal form on that design.",
        "reference_clock": baseline,
        "reference_speed_exact": critical_speed,
        "reference_speed_independent_count_interval": observed_speed,
        "reference_mass_exact": reference_mass,
        "local_trials": source.REPEATS,
        "source_count_receipt_sha256": sha256(read.RECEIPT.read_bytes()).hexdigest(),
        "panels": rows,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = study()
    if args.write:
        with RECEIPT.open("x") as sink:
            json.dump(result, sink, indent=2, allow_nan=False)
            sink.write("\n")
    else:
        source.verify.compare(json.loads(RECEIPT.read_text()), result)
    for panel in result["panels"]:
        print(panel["ruler_scale"], panel["dimers"], len(panel["model_lines"]))


if __name__ == "__main__":
    main()
