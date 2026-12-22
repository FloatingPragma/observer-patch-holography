"""Test a common relativistic dispersion on the three measured 15-port guide bands."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import asin, atan2, ceil, floor, hypot, log, pi, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.interval_echo.openwave.row_11_spectrum.mobile_bound import (
    measure as source,
    sector,
)


HERE = Path(__file__).resolve().parent
BANDS = Path(source.__file__).with_name("results.json")
FIELD = (
    BANDS.parents[2]
    / "electron_field/lepton_family/theorem_interfaces/compiled_light_branch/results.json"
)
MOMENTA = (0, 1, 2, 3)
SEED = 3131503


def energy_box(records, center, shots, tests):
    """Unwrap both clock quadratures with a simultaneous bound across both laws."""
    previous, uncertainty = 0.0, 2.0  # Isolated core bound; vacancy bandwidth is two.
    assert [r["time"] for r in records] == [2.0**p for p in source.POWERS]
    for row in records:
        t = row["time"]
        xy, errors = [], []
        for bright, dark, clock_refused, other_momentum in row["counts"]:
            assert bright + dark + clock_refused + other_momentum == shots
            accepted = bright + dark
            xy.append((bright - dark) / accepted)
            errors.append(sqrt(2 * log(2 * tests / 0.01) / accepted))
        x, y = xy
        radius = asin(hypot(*errors) / hypot(x, y)) / t + 4e-12
        phase = atan2(y, x)
        turns = round((previous * t - phase) / (2 * pi))
        frequency = (phase + 2 * pi * turns) / t
        assert t * (uncertainty + radius) < pi
        assert abs(frequency - previous) <= uncertainty + radius
        previous, uncertainty = frequency, radius
    value = Fraction(str(center)) + Fraction(str(frequency))
    width = Fraction(str(uncertainty))
    return value - width, value + width


def common_zero(rest_a, moving_a, rest_b, moving_b):
    """Enclose the energy offset equating two squared-energy increments."""

    def gap_and_midpoint(rest, moving):
        gap = (moving[0] - rest[1], moving[1] - rest[0])
        middle = ((moving[0] + rest[0]) / 2, (moving[1] + rest[1]) / 2)
        return gap, middle

    da, ma = gap_and_midpoint(rest_a, moving_a)
    db, mb = gap_and_midpoint(rest_b, moving_b)
    # z = -ma + db*(mb-ma)/(da-db), monotone in the independent interval factors.
    if not (da[0] > db[1] >= db[0] > 0 and mb[0] > ma[1]):
        raise ValueError("The recoil gaps or ordered energy midpoints are unresolved.")
    return (
        -ma[1] + db[0] * (mb[0] - ma[1]) / (da[1] - db[0]),
        -ma[0] + db[1] * (mb[1] - ma[0]) / (da[0] - db[1]),
    )


def outward(interval, digits=8):
    scale = 10**digits
    return [floor(interval[0] * scale) / scale, ceil(interval[1] * scale) / scale]


def compiled_control():
    held = json.loads(FIELD.read_bytes())["held_weak_residue_intervals"]
    lines = [
        [
            tuple(map(Fraction, f[k]))
            for k in ("rest_energy_enclosure", "held_energy_enclosure")
        ]
        for f in held["families"]
    ]
    offsets = [common_zero(*a, *b) for a, b in combinations(lines, 2)]
    intersection = max(z[0] for z in offsets), min(z[1] for z in offsets)
    assert intersection[0] <= 0 <= intersection[1]
    return {
        "scope": "Separate compiled Dirac field, three supplied family lines at one held axial momentum.",
        "axial_mode": held["axial_mode"],
        "period": held["period"],
        "common_offset_enclosure": outward(intersection, 12),
    }


def measure():
    archive = json.loads(BANDS.read_bytes())
    cases = archive["cases"]
    shots = archive["shots_per_setting"]
    tests = len(cases) * len(MOMENTA) * len(source.POWERS) * 2
    rng = np.random.default_rng(SEED)
    acquired, energies = {}, {}
    for row in cases:
        kappa, d = row["kappa"], row["defects"]
        m = MOMENTA[-1]
        predicted = row["ideal_lines"][m]
        calculated = sector.line(source.N, d, kappa, m)
        for field in ("offset", "core_weight", "center"):
            assert abs(calculated[field] - predicted[field]) < 2e-12
        assert calculated["residual"] < 2e-12
        # The archived line fixes the simulated probabilities across BLAS implementations.
        held = source.clock_banks(rng, m, d, predicted)
        acquired[f"{kappa}/{d}"] = held["records"]
        banks = [*row["momentum_metrology"], held]
        assert tuple(b["mode"] for b in banks) == MOMENTA
        center = predicted["center"]
        energies[kappa, d] = [
            energy_box(b["records"], center, shots, tests) for b in banks
        ]

    comparisons = {}
    for kappa in (8, 4):
        pairs = {}
        for a, b in combinations((1, 3, 5), 2):
            ea, eb = energies[kappa, a], energies[kappa, b]
            offsets = [common_zero(ea[0], ea[m], eb[0], eb[m]) for m in MOMENTA[1:]]
            pairs[f"{a}/{b}"] = {
                "offset_by_mode": {
                    str(m): outward(z)
                    for m, z in zip(MOMENTA[1:], offsets, strict=True)
                },
                "first_two_overlap": max(z[0] for z in offsets[:2])
                <= min(z[1] for z in offsets[:2]),
                "all_three_overlap": max(z[0] for z in offsets)
                <= min(z[1] for z in offsets),
            }
        comparisons[str(kappa)] = pairs
    return {
        "source_sha256": {
            str(p.relative_to(HERE.parents[3])): sha256(p.read_bytes()).hexdigest()
            for p in (BANDS, FIELD, Path(source.__file__), Path(sector.__file__))
        },
        "simultaneous_coverage_at_least": 0.99,
        "number_of_quadratures": tests,
        "new_receiver_mode": MOMENTA[-1],
        "simulated_starts_per_quadrature": shots,
        "mode_three_seed": SEED,
        "counts_order": [
            "bright",
            "dark",
            "timing_filter_refusal",
            "other_Fourier_outcome",
        ],
        "mode_three_records_by_kappa_and_defects": acquired,
        "pair_comparisons_by_kappa": comparisons,
        "compiled_positive_control": compiled_control(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    out = measure()
    receipt = HERE / "shared_recoil.json"
    if parser.parse_args().write:
        receipt.write_text(json.dumps(out, indent=2) + "\n")
    else:
        assert out == json.loads(receipt.read_bytes())
    print(json.dumps(out["pair_comparisons_by_kappa"], indent=2))
