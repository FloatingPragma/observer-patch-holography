"""Calibrate both signs of an isolated parent, then propagate the exposed event bounds."""

import argparse
from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
SHORT = Path(
    "model/candidate_laws/interval_echo/openwave/row_20_electric/guard_echo/short"
)


def calibrate():
    from model.candidate_laws.interval_echo.openwave.row_20_electric.guard_echo import (
        verify,
    )
    from model.candidate_laws.interval_echo.openwave.row_20_electric.guard_echo.short import (
        calendar,
    )

    # Basis order: parked pin, first outer rail, other parent rail. Read both rail words.
    dwell, wait = calendar.pin_for_phase(pi / 2)
    _, _, echo = calendar.local_echo(dwell)
    phase = np.kron(echo, np.eye(2))
    inv_phase = np.linalg.matrix_power(phase, 3)
    projectors = [
        np.diag([int(bool(i & 2)) == outer for i in range(8)])
        for outer in (True, False)
    ]
    include = np.eye(8)[:, [6, 5]]
    identity = np.eye(2)
    x = np.array([[0.0, 1.0], [1.0, 0.0]])

    def turn(t):
        return np.kron(
            np.diag(verify.private_wait((5,), t)), verify.native_layer((6, 6), 0, t)
        )

    forward = inv_phase @ turn(pi / 2) @ phase
    restore = inv_phase @ turn(3 * pi / 2) @ phase
    residuals, histories = [], []
    for z, rail_read in zip((1, -1), projectors, strict=True):
        z_ideal = include.T @ rail_read @ include
        for s, detector in zip((1, -1), projectors, strict=True):
            actual = restore @ detector @ forward @ rail_read @ include
            ideal = include @ ((identity + s * x) / 2) @ z_ideal
            overlap = np.vdot(ideal, actual)
            error = np.linalg.norm(actual - (overlap / abs(overlap)) * ideal, ord=2)
            residuals.append(float(error))
            initial = np.array([1.0, 1.0]) / sqrt(2)
            histories.append(
                {
                    "rail": z,
                    "exchange": s,
                    "probability_from_lower_parent": round(
                        float(np.linalg.norm(actual @ initial) ** 2), 13
                    ),
                }
            )
    # ||K rho K† - J rho J†||_1 <= 2||K-J|| for contractions, including spectators.
    # Two z histories per retained exchange sign. The fixed slack exceeds matrix roundoff.
    error_allowance = 1e-8
    if 4 * max(residuals) >= error_allowance or any(
        abs(h["probability_from_lower_parent"] - 0.25) > 1e-10 for h in histories
    ):
        raise ValueError("Unequal or invasive parent herald on the native columns")
    return {
        "pin_dwell": dwell,
        "pin_private_wait": wait,
        "forward_and_restore_elapsed": 8 * (dwell + 2 * wait) + 2 * pi,
        "max_branch_operator_discrepancy": max(residuals),
        "per_exchange_and_later_event_probability_allowance": error_allowance,
        "four_initial_records": histories,
    }


def replay(source):
    sys.path.insert(0, str(source))
    from model.candidate_laws.interval_echo.openwave.row_20_electric.guard_echo import (
        verify,
    )
    from model.candidate_laws.interval_echo.openwave.row_20_electric.guard_echo.short import (
        calendar,
    )

    meter = calibrate()
    path = source / SHORT / "results.json"
    data = json.loads(path.read_bytes())["panels"]["1"]["finite_guide_records"]
    rows = {}
    for length, panel in data.items():
        _, _, degrees, _ = calendar.geometry(int(length))
        splits = [
            abs(verify.private(left, 2) - verify.private(right, 2))
            for left, right in zip(degrees[2::2], degrees[3::2], strict=True)
        ]
        if len(splits) != int(length) - 1 or max(splits) != 0:
            raise ValueError(
                "The isolated spectator accrued orientation-dependent private phases"
            )
        bounds = {}
        for name in ("parent", "cold", "source_cut"):
            row = panel["arms"][name]["parent_and_aperture_rows"][0]
            record = row["complete_postclock_vacuum_record"]
            amplitude = sqrt(
                record["untouched_one_excitation_clock_then_vacuum_weight"]
            )
            pad = sqrt(record["no_light_single_mode_physical_vacuum_tag_upper"])
            limits = [max(0, amplitude - pad) ** 2, (amplitude + pad) ** 2]
            if not np.allclose(
                limits,
                record["isolated_single_light_mode_tag_interval"],
                atol=1e-15,
                rtol=1e-14,
            ):
                raise ValueError("The matched single-product intervals disagree")
            bounds[name] = limits
        allowance = meter["per_exchange_and_later_event_probability_allowance"]
        excess = (
            bounds["parent"][0] - max(bounds["cold"][1], bounds["source_cut"][1])
        ) / 2 - 2 * allowance
        energy = panel["ordinary_energy"]
        if not (
            excess > 0
            and 0
            < energy["ordinary_one_mode_minus_vacuum"]
            < 0.1 * energy["isolated_parent_mean_energy"]
        ):
            raise ValueError("Heralded release or independent light threshold failed")
        rows[length] = {
            "shuttered_bath_dimers": len(splits),
            "maximum_private_orientation_splitting": max(splits),
            "original_arm_intervals": bounds,
            "matched_excess_lower_per_all_launches": excess,
            "ordinary_mode_energy": energy["ordinary_one_mode_minus_vacuum"],
            "one_tenth_isolated_parent_energy": 0.1
            * energy["isolated_parent_mean_energy"],
        }
    if set(rows) != {"23", "45"}:
        raise ValueError("Both exposed lengths are required")
    return {
        "input_sha256": sha256(path.read_bytes()).hexdigest(),
        "native_parent_meter": meter,
        "exposed_lengths": rows,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    data = replay(parser.parse_args().source.resolve())
    print(json.dumps(data, indent=2, allow_nan=False))
