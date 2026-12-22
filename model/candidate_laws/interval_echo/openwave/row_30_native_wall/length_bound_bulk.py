"""A local virtual-exchange reference and controlled native boundary correction."""

import argparse
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import ceil, floor
from pathlib import Path
import platform

import numpy as np
import scipy

from .length_bound import (
    ENERGY_SCALE,
    ROOT_SCALE,
    VECTOR_SCALE,
    certify_frame,
    square_root,
)
from .long_wave_operator import build_sector, check_native_blocks, frame, geometry


T33 = Fraction(1, 132)
T65 = Fraction(1, 260)
T97 = Fraction(1, 388)
BULK_REST_FREQUENCY = Fraction(63, 2) + T33
BULK_CURVATURE = Fraction(1, 2) + 4 * T65
BULK_SPEED_SQUARED = 2 * BULK_REST_FREQUENCY * BULK_CURVATURE
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
RECEIPT = HERE / "length_bound.json"
PREFIXES = (18, 20)
PRINT_SCALE = 10**8
CERTIFICATE_INPUTS = (
    HERE / "length_bound.py",
    HERE / "length_bound_bulk.py",
    HERE / "long_wave_operator.py",
    HERE / "measure.py",
    HERE.parent / "row_20_electric" / "experiment.py",
    ROOT / "model/candidate_laws/contrast_memory_spherical_v1/law.py",
    ROOT / "model/executable_model/carrier.py",
)


@dataclass(frozen=True)
class DispersionBound:
    wave_number: tuple[Fraction, Fraction]
    frequency: tuple[Fraction, Fraction]
    boundary_correction: tuple[Fraction, Fraction]
    beyond_second_order: tuple[Fraction, Fraction]
    frequency_squared_error: Fraction


def twice_diagonal(dimers, word, right):
    """Exact diagonal on an admitted half-stock word with parked endpoints."""
    width = 2 * dimers
    load, stock, private = 1, 0, 0
    for j in range(width):
        load ^= 1 - ((word >> j) & 1)
        stock += load
        private += load * (j % 4 >= 2)
    load ^= 1 - ((word >> width) & 1)
    assert stock == dimers and load == right
    return 65 * (width + 1 - word.bit_count()) + 64 * private


def virtual_exchange_terms(dimers, right):
    """Enumerate all single virtual exits from the least-wall subspace."""
    width = 2 * dimers
    initial = [1 << j for j in range(0, width + 1, 2)] if right else [0]
    reference = twice_diagonal(dimers, initial[0], right)
    connected = defaultdict(list)
    for i, word in enumerate(initial):
        assert twice_diagonal(dimers, word, right) == reference
        for j in range(width - 1):
            if word & (1 << (j + 1)):
                continue
            target = word ^ ((1 << j) | (1 << (j + 2)))
            if target.bit_count() > right:
                connected[target].append(i)
    terms = defaultdict(Fraction)
    for word, origin in connected.items():
        twice_gap = reference - twice_diagonal(dimers, word, right)
        assert twice_gap in (66, 130, 194)
        term = Fraction(1, 2 * twice_gap)
        for i, j in product(origin, repeat=2):
            terms[i, j] += term
    return dict(terms)


def check_local_coefficients(dimers):
    """Verify the proposed local coefficients without using held frequencies."""
    assert dimers >= 2 and dimers % 2 == 0
    host = dimers * T65 + (dimers // 2) * T33 + (dimers // 2 - 1) * T97
    assert virtual_exchange_terms(dimers, 0) == {(0, 0): host}
    wave = virtual_exchange_terms(dimers, 1)
    interior = -2 * T65 - T33
    expected = {(i, i): host + interior for i in range(dimers + 1)}
    expected[0, 0] += T65 + T97
    expected[dimers, dimers] += T65 + T33
    for i in range(dimers - 1):
        expected[i, i + 2] = expected[i + 2, i] = T65
    assert {pair: value for pair, value in expected.items() if value} == wave


def interval_difference(a, b):
    return a[0] - b[1], a[1] - b[0]


def read_error(variance, maximum, sine):
    return 2 * square_root(variance)[1] * sine + 2 * maximum * sine**2


def read_projection(z, error, dimers):
    """Enclose the conditional spatial moments, including terminal weights."""
    wall = [int(v) for v in z[: dimers + 1]]
    norm_squared = sum(v**2 for v in wall)
    projected = square_root(Fraction(norm_squared, int(z @ z)))[0]
    assert projected > error
    sine = error / (projected - error)
    assert sine < 1

    padded = [0, 0, *wall, 0, 0]
    nearest = [Fraction(-(padded[i + 1] + padded[i + 3]), 2) for i in range(dimers + 1)]
    mu = sum(a * b for a, b in zip(wall, nearest, strict=True)) / norm_squared
    variance = sum(a**2 for a in nearest) / norm_squared - mu**2
    variance_upper = (square_root(variance)[1] + (1 + abs(mu)) * sine) ** 2
    edge_bounds = []
    for endpoint in (wall[0], wall[-1]):
        p = Fraction(endpoint**2, norm_squared)
        error_p = read_error(p * (1 - p), 1, sine)
        edge_bounds.append((max(0, p - error_p), min(1, p + error_p)))
    left, right = edge_bounds
    boundary = (
        (2 * T65 + T97) * left[0] + (2 * T65 + T33) * right[0],
        4 * T65 * variance_upper
        + (2 * T65 + T97) * left[1]
        + (2 * T65 + T33) * right[1],
    )

    # This second-order operator's Rayleigh quotient uses the joint projected
    # record, so its expectation is sharper than separately enclosing all its terms.
    onsite = [-2 * T65 - T33] * (dimers + 1)
    onsite[0] += T65 + T97
    onsite[-1] += T65 + T33
    action = [
        h + T65 * (padded[i] + padded[i + 4]) + onsite[i] * wall[i]
        for i, h in enumerate(nearest)
    ]
    center = sum(a * b for a, b in zip(wall, action, strict=True)) / norm_squared
    variance = sum(a**2 for a in action) / norm_squared - center**2
    radius = read_error(variance, 1 + 4 * T65 + T33, sine)
    frequency = Fraction(65, 2) - center
    return boundary, (frequency - radius, frequency + radius)


def compare_bulk(wave, host, vectors, *, dimers):
    """Bound the corrected dispersion for every fully resolved q ≤ 1/2 line.

    The reference uses native local coefficients and does not fit wave
    frequencies. The enclosure uses the separately certified full energies
    and conditional spatial records; it is a finite calculation.
    """
    check_local_coefficients(dimers)
    assert len(wave.lines) == dimers + 1 and len(host.lines) == 1
    assert host.diagonal_reference - wave.diagonal_reference == Fraction(65, 2)
    coordinates = np.rint(vectors * VECTOR_SCALE).astype("<i8")
    assert sha256(coordinates.tobytes()).hexdigest() == wave.dyadic_frame_sha256
    taylor_coefficient = Fraction(1, 24) + Fraction(4, 3) * T65
    fourth_order = max(2 * BULK_REST_FREQUENCY * taylor_coefficient, BULK_CURVATURE**2)
    results = []
    for i, line in enumerate(wave.lines):
        q = line.wave_number
        assert q is not None
        if q[1] > Fraction(1, 2):
            continue
        boundary, second_order = read_projection(
            coordinates[:, i], line.vector_error, dimers
        )
        exact_frequency = interval_difference(host.lines[0].energy, line.energy)
        remainder = interval_difference(exact_frequency, second_order)
        bulk_error = max(
            abs(value) for value in interval_difference(remainder, boundary)
        )
        bulk_ceiling = BULK_REST_FREQUENCY + BULK_CURVATURE * q[1] ** 2
        squared_error = fourth_order * q[1] ** 4 + bulk_error * (
            2 * bulk_ceiling + bulk_error
        )
        results.append(
            DispersionBound(q, exact_frequency, boundary, remainder, squared_error)
        )
    return tuple(results)


def inputs():
    """Record the complete named finite term, geometry and comparison regime."""
    return {
        "certificate": "Ungated released electric neutral wall, second-order bulk reference",
        "regime": "Local development comparison, no new prospective selection",
        "prefix_dimers": list(PREFIXES),
        "route": "First ports of the native 320-owner inherited electric response route",
        "degree_repeat": [6, 6, 5, 5],
        "ordinary_stock": "Half occupied by load 2 and half by load 0",
        "interior_contact": "Every native blank contact free; reference load zero",
        "wave_parked_boundary_loads": [2, 2],
        "host_parked_boundary_loads": [2, 0],
        "wave_retained_maximum_equal_bonds": 5,
        "host_retained_maximum_equal_bonds": 4,
        "contrast": 8,
        "isolated_unlike_contact_cost": "65/2",
        "exchange_magnitude": "1/2",
        "degree_five_private_load_cost_increment": "32",
        "frequency_units": "Matched host minus wall eigenfrequency per native exchange exposure",
        "wave_number_units": "Radians per one-wall displacement (two ports)",
        "maximum_resolved_wave_number": "1/2",
        "virtual_exchange_weights_for_costs_33_65_97": [str(T33), str(T65), str(T97)],
        "bulk_rest_frequency": str(BULK_REST_FREQUENCY),
        "bulk_frequency_curvature": str(BULK_CURVATURE),
        "bulk_squared_frequency_slope": str(BULK_SPEED_SQUARED),
        "dyadic_denominators": {
            "vector": VECTOR_SCALE,
            "energy": ENERGY_SCALE,
            "square_root": ROOT_SCALE,
        },
        "source_sha256": {
            str(path.relative_to(ROOT)): sha256(path.read_bytes()).hexdigest()
            for path in CERTIFICATE_INPUTS
        },
    }


def run():
    check_native_blocks()
    for length in range(2, 45, 2):
        check_local_coefficients(length)
    panels = []
    for n in PREFIXES:
        host = build_sector(n, 0, 4)
        he, hv = frame(host, 1)
        hb = certify_frame(host, he, hv, dimers=n, endpoint=0)
        del he, hv

        wave = build_sector(n, 2, 5)
        we, wv = frame(wave, n + 1)
        wb = certify_frame(wave, we, wv, dimers=n, endpoint=2)
        low = compare_bulk(wb, hb, wv, dimers=n)
        assert len(low) == 3
        panels.append(
            {
                "physical_structure": {
                    "dimers": n,
                    "ports_with_parked_endpoints": list(geometry(n)[0]),
                    "isolated_wave_lines": len(wb.lines),
                    "retained_words_host": len(host.walls),
                    "retained_words_wave": len(wave.walls),
                    "crossing_words_host": len(host.outside_walls),
                    "crossing_words_wave": len(wave.outside_walls),
                    "wave_diagonal_reference": str(wb.diagonal_reference),
                    "host_diagonal_reference": str(hb.diagonal_reference),
                },
                "low_lines": low,
                "line_approximations": wb.lines[: len(low)],
            }
        )
        del host, wave, we, wv
    return {"inputs": inputs(), "runs": panels}


def grid_text(integer):
    magnitude = abs(integer)
    sign = "-" if integer < 0 else ""
    return f"{sign}{magnitude // PRINT_SCALE}.{magnitude % PRINT_SCALE:08d}"


def outward_band(interval):
    # Keep an additional outward decimal tick above the exact computed endpoints.
    return [
        grid_text(floor(interval[0] * PRINT_SCALE) - 1),
        grid_text(ceil(interval[1] * PRINT_SCALE) + 1),
    ]


def outward_ceiling(value):
    return grid_text(ceil(value * PRINT_SCALE) + 1)


def line_record(result, line):
    return {
        "wave_number": result.wave_number,
        "frequency": result.frequency,
        "boundary_correction": result.boundary_correction,
        "beyond_second_order": result.beyond_second_order,
        "vector_error_upper": line.vector_error,
        "frequency_squared_error_upper": result.frequency_squared_error,
    }


def archive(result):
    return {
        "inputs": result["inputs"],
        "arithmetic": "Integer dyadic enclosure and rational interval arithmetic",
        "creation_environment": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "runs": [
            {
                "physical_structure": panel["physical_structure"],
                "low_lines": [
                    {
                        key: (
                            outward_band(value)
                            if isinstance(value, tuple)
                            else outward_ceiling(value)
                        )
                        for key, value in line_record(bound, line).items()
                    }
                    for bound, line in zip(
                        panel["low_lines"], panel["line_approximations"], strict=True
                    )
                ],
            }
            for panel in result["runs"]
        ],
    }


def check_receipt(result, old):
    if old["inputs"] != result["inputs"]:
        raise ValueError("The archived source or geometric regime differs")
    if old["arithmetic"] != "Integer dyadic enclosure and rational interval arithmetic":
        raise ValueError("The archived arithmetic description differs")
    for saved, panel in zip(old["runs"], result["runs"], strict=True):
        if saved["physical_structure"] != panel["physical_structure"]:
            raise ValueError("The retained native sector differs")
        for stored, actual, trial in zip(
            saved["low_lines"],
            panel["low_lines"],
            panel["line_approximations"],
            strict=True,
        ):
            detail = line_record(actual, trial)
            if stored.keys() != detail.keys():
                raise ValueError("The archived lines use a different record alphabet")
            for key, value in detail.items():
                if isinstance(value, tuple):
                    lo, hi = map(Fraction, stored[key])
                    if not lo <= value[0] <= value[1] <= hi:
                        raise ValueError(
                            f"Native replay exceeds the archived {key} interval"
                        )
                elif value > Fraction(stored[key]):
                    raise ValueError(f"Native replay exceeds the archived {key}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--check", action="store_true", help="Verify the saved outward bounds (default)"
    )
    mode.add_argument("--write", action="store_true", help="Create the initial receipt")
    args = parser.parse_args()
    result = run()
    if args.write:
        with RECEIPT.open("x", encoding="utf-8") as output:
            output.write(json.dumps(archive(result), indent=2) + "\n")
    else:
        check_receipt(result, json.loads(RECEIPT.read_text(encoding="utf-8")))
    print(
        "Certified three low-wave lines and the finite bulk corrections on each native prefix."
    )


if __name__ == "__main__":
    main()
