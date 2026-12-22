"""Read the two charge-current fringes on each existing parent and clock occurrence."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import cos, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.contrast_memory_spherical_v1 import law
from model.candidate_laws.interval_echo.openwave.row_20_electric import experiment
from model.executable_model import federation
from model.experiments.interval_echo_consensus.signed_effects import (
    fixed_pointer as pointer,
)
from model.experiments.material_inertia.pair_spectrum.native_source_probe import (
    physical,
)
from model.experiments.material_inertia.pair_spectrum.native_source_probe.measure import (
    routes,
)

from ...passive_decay.measure import compare_records

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "link_aperture/results.json"
SIGNS = (-2, 0, 2)
DWELLS = (Fraction(8, 31), Fraction(16, 31))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def contact_calibration(dwell, kappa):
    """Full ternary data/contact operator with the analyzer calibrated separately."""
    native = law.seam_term(kappa)
    bare, contrast = law.local_term_parts()
    all_columns = (bare + kappa * contrast)[:, :9]
    np.testing.assert_allclose(all_columns[:9], native, atol=2e-14, rtol=0)
    np.testing.assert_allclose(all_columns[9:], 0, atol=2e-14, rtol=0)
    evolution = np.eye(9, dtype=complex)
    loads = np.array([a for a, _ in law.SRC])
    for kind, _, _, ratio in pointer.diagonal_word(0, 1, dwell):
        time = pi * float(ratio)
        if kind == "reference":
            evolution = np.exp(-8j * time * loads**2)[:, None] * evolution
        else:
            evolution = expm(-1j * time * native) @ evolution
    expected = np.exp(-1j * pi * float(dwell) * np.diag(native))
    np.testing.assert_allclose(evolution, np.diag(expected), atol=1e-12, rtol=0)
    # Integrated current can be positive or negative even if its mean is zero.
    differences = [
        native[3 * a + 2, 3 * a + 2] - native[3 * a, 3 * a] for a in range(3)
    ]
    strength = differences[0]
    np.testing.assert_array_equal(differences, [strength, 0, -strength])
    if kappa == 8:
        for a in range(3):
            arms = np.diag(native)[[3 * a, 3 * a + 2]]
            common = float(np.mean(arms) - np.mean(np.diag(native)[[3, 5]]))
            np.testing.assert_allclose(
                np.exp(-1j * common * pi * float(dwell)), 1, atol=1e-13
            )
    return float(strength)


def exits(q, dwell, strength):
    angle = pi * float(dwell) * strength * q
    return {
        axis: [(1 + value) / 2, (1 - value) / 2]
        for axis, value in (("X", cos(angle)), ("Y", sin(angle)))
    }


def native_boundary_oracle(dwell):
    # Every input of three material qutrits, two probe rails and both final
    # probe words. The third material rail is inside and does not cross.
    ids = np.array(
        [
            np.array([a, b, c, 2, 0]) @ [81, 27, 9, 3, 1]
            for a, b, c in product(range(3), repeat=3)
        ]
    )
    inputs = np.eye(243)[:, ids]
    basis = pointer.neutral_basis(3, 4)
    field = pointer.diagonal_word(1, 4, dwell) + pointer.diagonal_word(2, 4, dwell)
    t = 1 / 260
    flight = expm(-1j * t * law.seam_term(8))
    sequence = basis + pointer.inverse(field) + [("contact", 0, 1, t / pi)] + field
    native = physical.primitive(sequence, inputs)
    maximum = 0.0
    for axis in ("X", "Y"):
        analyzer = (
            [pointer.pulse("reference", 4, 4, Fraction(1, 64))] if axis == "Y" else []
        )
        out = physical.primitive(analyzer + pointer.inverse(basis), native)
        expected = np.zeros_like(abs(out) ** 2)
        for j, (a, b, c) in enumerate(product(range(3), repeat=3)):
            for dest, (u, v) in enumerate(law.SRC):
                weight = abs(flight[dest, 3 * a + b]) ** 2
                rows = (9 * u + 3 * v + c) * 9 + np.array([6, 2])
                expected[rows, j] = weight * np.array(exits(v - b, dwell, 32.5)[axis])
        error = float(np.max(abs(abs(out) ** 2 - expected)))
        check(
            error < 2e-12,
            "Native single-opening calibration disagrees with transported charge",
        )
        maximum = max(maximum, error)
    return maximum


def instrument_ports(board, packet, guide):
    former = packet["pointer_routes"].values()
    protected = {p // 12 for p in guide}
    protected.update(m["pointer_ports"][0] // 12 for m in former)
    station = routes(board, protected)
    probe = [station["source_park"], station["source_cross"]]
    visits = []
    for rail in packet["aperture_ports"]:
        idx = station["target_ports"].index(rail)
        walk = station["endpoint_transposition_paths"][idx]
        hops = physical.validate_route(board, walk, *probe)
        check(
            walk[0] == rail and walk[-1] == station["interaction_port"], "Wrong target"
        )
        visits.append({"rail": rail, "path": walk, "round_trip_swaps": 2 * hops})
    return {
        "source_dimer": probe,
        "station": station["interaction_port"],
        "visits": visits,
    }


def joined_arm(rows, probe):
    records = []
    for row in rows:
        rates = np.array(row["charge_then_clock_per_original_launch"])
        check(
            rates.shape == (3, 2) and rates.min() >= 0,
            "Incomplete charge and clock bank",
        )
        fringe = {}
        for axis in ("X", "Y"):
            transfer = np.array([probe[str(q)][axis] for q in SIGNS])
            joint = rates[:, :, None] * transfer[:, None, :]
            np.testing.assert_allclose(joint.sum(axis=2), rates, rtol=0, atol=1e-14)
            fringe[axis] = joint.tolist()
        records.append({"parent_exchange": row["parent_exchange"], "banks": fringe})
    return records


def run():
    previous = json.loads(SOURCE.read_bytes())
    board = federation(2)
    _, path, _ = experiment.guide(board)
    settings = []
    for dwell in DWELLS:
        strengths = {k: contact_calibration(dwell, k) for k in (0, 8)}
        native = {str(q): exits(q, dwell, strengths[8]) for q in SIGNS}
        changed = {str(q): exits(q, dwell, strengths[0]) for q in SIGNS}
        check(
            native["0"]["X"] == [1, 0] and native["0"]["Y"] == [0.5, 0.5],
            "Balanced probe disagrees with the matched empty current",
        )
        check(
            abs(native["2"]["Y"][0] - native["-2"]["Y"][0]) > 0.5,
            "Signed standards are unresolved",
        )
        check(
            abs(native["2"]["X"][0] - changed["2"]["X"][0]) > 0.05,
            "Matched exchange-only contact reproduces the native strength",
        )
        panels = []
        for length, panel in previous["panels"].items():
            for entry in panel["first_link_and_aperture_arms"]:
                src = entry["decay"]
                if src["common_drive"] != "native" or src["first_link_fraction"] != 1:
                    continue
                width = entry["dimers_in_aperture"]
                geometry = entry["geometry"]
                guide = path[1 : 1 + 2 * int(length)]
                check(
                    list(guide[-2 * width :]) == geometry["aperture_ports"],
                    "Aperture moved",
                )
                laws = {
                    arm: joined_arm(entry[arm]["record_banks"], native)
                    for arm in ("decay", "cold", "cut_parent")
                }
                intervals = []
                for arm, records in laws.items():
                    first = records[0]
                    check(
                        first["parent_exchange"] == 1,
                        "Parent record is not its lower level",
                    )
                    for axis in ("X", "Y"):
                        banks = [np.array(rec["banks"][axis]) for rec in records]
                        np.testing.assert_allclose(
                            sum(np.sum(b) for b in banks[:2]), 1, atol=2e-12
                        )
                        np.testing.assert_allclose(banks[2].sum(), 1, atol=2e-12)
                    p = first["banks"]["X"][1][0][0]
                    pad = sqrt(
                        entry[arm]["record_banks"][0]["no_preopening_light_tag_upper"]
                    )
                    intervals.append(
                        (max(0.0, sqrt(p) - pad) ** 2, (sqrt(p) + pad) ** 2)
                    )
                surplus = intervals[0][0] - max(intervals[1][1], intervals[2][1])
                check(
                    surplus > 0,
                    "No light excess with the probe return and both charge pointers",
                )
                check(
                    all(
                        sum(np.array(laws["decay"][0]["banks"]["Y"])[j].ravel()) > 0
                        for j in (0, 2)
                    ),
                    "A signed transported branch has disappeared",
                )
                panels.append(
                    {
                        "dimers": int(length),
                        "aperture_dimers": width,
                        "geometry": instrument_ports(board, geometry, guide),
                        "joined_probabilities": laws,
                        "light_excess_with_probe_return": surplus,
                    }
                )
        settings.append(
            {
                "dwell_in_pi_units": str(dwell),
                "charge_order": list(SIGNS),
                "probe_exits": ["20", "02"],
                "native_standards": native,
                "exchange_only_standards": changed,
                "native_five_qutrit_max_abs_error": native_boundary_oracle(dwell),
                "panels": panels,
            }
        )
    return {
        "protocol_sha256": sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        "opening_sha256": sha256(SOURCE.read_bytes()).hexdigest(),
        "settings": settings,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write", action="store_true", help="Create the development receipt once"
    )
    args = parser.parse_args()
    receipt = HERE / "results.json"
    result = run()
    if args.write:
        with receipt.open("x") as file:
            file.write(json.dumps(result, indent=1, allow_nan=False) + "\n")
    else:
        compare_records(result, json.loads(receipt.read_bytes()))
    print(
        "Both signed current standards and all four light, balanced, probe-return records pass."
    )


if __name__ == "__main__":
    main()
