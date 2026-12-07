"""Predict a freely released rail vacancy using separate source and probe calibrations."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from ..stress.strain import spectroscopy as spec

HERE = Path(__file__).resolve().parent


def measured_integer(interval):
    low, high = interval
    a, b = math.ceil(low), math.floor(high)
    if a != b:
        raise ValueError(f"Meter does not select one allowed integer in {interval}")
    return a


def acquire():
    paths = dict(
        source=HERE.parent / "stress/strain/spectroscopy.json",
        rail=HERE / "matter/probe.json",
        clock=HERE / "clock/readings.json",
    )
    src, rail, clock = (json.loads(p.read_bytes()) for p in paths.values())
    if not (
        src["manifests"] == rail["manifests"] == clock["run_manifest_sha256"]
        and src["parent_park_sha256"]
        == rail["source_receipt_sha256"]
        == clock["measured_preparation_sha256"]
    ):
        raise ValueError("Different source runs or preparations")
    rng = np.random.default_rng(2026120731)
    chip = spec.hand_chip()
    records = {}
    for name, material in rail["panels"].items():
        spec_panel = src["panels"][name]
        clock_panel = clock["panels"][name]
        station = material["apparatus"]
        if not (
            station["dimer"] == spec_panel["dimer"] == clock_panel["owners"]
            and station["withdrawn_contacts"]
            == spec_panel["withdrawn_contacts"]
            == clock_panel["withdraw_left_then_right_contact"]
        ):
            raise ValueError("Unmatched source contact")
        baseline = spec_panel["settings"]["intact"]["intervals"]
        withdrawn = spec_panel["settings"]["left"]["intervals"]
        detuning = measured_integer(baseline["detuning"])
        shift = measured_integer(withdrawn["detuning"]) - detuning
        js = measured_integer(baseline["exchange"])
        # Enroll the independently guarded reference while calibrating the rail.
        # Only its 2x2 block is used to generate these new simulated counts.
        reference = np.array(station["twice_generator"]["intact"][1]) / 2
        bank = spec.read(
            rng, chip, reference[0, 0] - reference[1, 1], -2 * reference[0, 1], 0.30
        )
        calibrated = spec.decode(bank)
        p = measured_integer(calibrated["detuning"])
        jp = measured_integer(calibrated["exchange"])
        # One quadratic load contact gives k*(x-y)^2 for vacancy indicators.
        # Opening it with the probe outside subtracts k from source detuning.
        interaction = 2 * shift
        H = np.diag([p + detuning + interaction, detuning, p, 0.0])
        for i in range(4):
            H[i, i ^ 1] = -jp / 2
            H[i, i ^ 2] = -js / 2
        if detuning != 0 or js <= 0 or jp <= 0:
            raise ValueError("Balanced parity preparation unavailable")
        modes = [np.array([0, 1, 0, sign]) / math.sqrt(2) for sign in (1, -1)]
        checks = []
        for span, obs in zip(
            material["local_duration_intervals"],
            material["settings"]["intact"]["appointments"],
            strict=True,
        ):
            evolution = expm(-1j * H * np.mean(span))
            predictions = [
                float(np.linalg.norm((evolution @ mode)[[0, 2]]) ** 2) for mode in modes
            ]
            observed = [
                obs["observed_inner"][k] / rail["shots"] for k in ("lower", "upper")
            ]
            # Norm of i[H,P_inner] equals |Jp|/2. Independent binomial
            # counting radius covers all 2*2*3 held probabilities at once.
            eps = math.sqrt(math.log(2 * 12 / 0.01) / (2 * rail["shots"]))
            tolerance = eps + abs(jp) * (span[1] - span[0]) / 4
            if any(
                abs(y - z) > tolerance
                for y, z in zip(predictions, observed, strict=True)
            ):
                raise ValueError("Held detector counts miss the calibrated forecast")
            checks.append(
                dict(
                    local_hand_time=span,
                    expected_lower_upper=[round(value, 10) for value in predictions],
                    observed_lower_upper=observed,
                    tolerance=math.ceil(tolerance * 1e10) / 1e10,
                )
            )
        # Unblind the deposited joint generator only after forecasting and
        # scoring the held counts. It is absent from the fitted inputs.
        native = np.array(station["twice_generator"]["intact"][0]) / 2
        if not np.array_equal(H, native - np.eye(4) * native[-1, -1]):
            raise ValueError("Independent finite generator audit disagrees")
        records[name] = dict(
            source_dimer=station["dimer"],
            rail=station["rail_from_inner_to_outer"],
            guard_clock_owner=material["clock_owner"],
            reference_bank=bank,
            reference_clock_and_stock_fit=calibrated,
            source_detuning=detuning,
            exchange_source=js,
            exchange_probe=jp,
            probe_baseline_detuning=p,
            contact_change_at_source=shift,
            predicted_joint_contact=interaction,
            held=checks,
        )
    return dict(
        release=rail["release"],
        manifest_sha256=rail["manifests"],
        source_sha256={k: sha256(v.read_bytes()).hexdigest() for k, v in paths.items()},
        seed=2026120731,
        reference_shots_per_basis=spec.SHOTS,
        panels=records,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    output = json.dumps(acquire(), indent=2, allow_nan=False) + "\n"
    target = HERE / "forecast.json"
    if args.write:
        target.write_text(output)
    elif target.read_text() != output:
        raise RuntimeError("Cross-instrument forecast differs")
    print(
        "Verified independent clock and contact forecasts against all 12 held probabilities."
    )
