"""Reproduce the archived radial guide and native clock comparison on the original Level 1 material cohort."""

import json
from hashlib import sha256
from io import BytesIO
from pathlib import Path

import numpy as np

from ...reciprocal_seam_history.source import archived_decoder, archived_run_bytes


V3 = Path(__file__).resolve().parents[1]
C_SI = 299_792_458
PLANCK_TIME_S = 5.391247e-44


def compare():
    readout = json.loads((V3 / "spacetime/radial-acquisition.json").read_text())
    decode_record, schema = archived_decoder()
    archive = archived_run_bytes("level1-seed2026120113.npz")
    if sha256(archive).hexdigest() != readout["native_archive_sha256"]:
        raise ValueError("Radial guide and native clock records differ from the archived cohort")

    output = []
    with np.load(BytesIO(archive)) as native:
        for endpoint in readout["added_path_experiment"]["endpoint_results"]:
            receiver = endpoint["receiver"]
            experiments = sorted(endpoint["tests"], key=lambda test: test["held_chain_hops"])
            near, far = experiments
            terminal = decode_record(native["primary_rows"][receiver].tobytes(), schema=schema)["terminal"]
            readings = []
            for test in experiments:
                source = test["source"]
                source_terminal = decode_record(native["primary_rows"][source].tobytes(), schema=schema)["terminal"]
                entry = int(native["first_receipts"][receiver, source])
                if entry == 65535 or entry >> 4 != test["held_chain_hops"]:
                    raise ValueError("Held route and native sharp arrival disagree")
                readings.append({
                    "source": source,
                    "native_first_receipt_version": entry >> 4,
                    "source_terminal_exposures_in_pi_over_six": source_terminal.get("clock_exposure_pi_over_six"),
                    "guide_range_seams": test["inferred_range_in_seam_units"],
                    "guide_joint_99_interval_seams": test["joint_99_range_interval"],
                })
            near_lo, near_hi = near["joint_99_range_interval"]
            far_lo, far_hi = far["joint_99_range_interval"]
            if not 0 < near_lo <= near_hi < far_lo <= far_hi:
                raise ValueError("Near and far guide intervals fail to separate")
            output.append({
                "receiver": receiver,
                "receiver_terminal_exposures_in_pi_over_six": terminal.get("clock_exposure_pi_over_six"),
                "receiver_comparison_copies": terminal["receiver_comparison_copies"],
                "source_readings": readings,
                "guide_far_to_near_ratio": far["inferred_range_in_seam_units"] / near["inferred_range_in_seam_units"],
                "guide_joint_99_ratio_enclosure": [far_lo / near_hi, far_hi / near_lo],
            })
    conversions = []
    for multiplier in (1, 2):
        pulse_seconds = multiplier * PLANCK_TIME_S
        length_per_seam = C_SI * pulse_seconds
        conversions.append({
            "assumed_seconds_per_pulse": pulse_seconds,
            "metres_per_seam_if_null_speed_is_one_seam_per_pulse": length_per_seam,
            "source_5_endpoint_ranges": [
                {"receiver": entry["receiver"], "metres": reading["guide_range_seams"] * length_per_seam,
                 "conditional_joint_99_interval_metres": [r * length_per_seam for r in reading["guide_joint_99_interval_seams"]]}
                for entry in output for reading in entry["source_readings"] if reading["source"] == 5
            ],
        })
    return {"archive_sha256": readout["native_archive_sha256"], "endpoints": output,
            "counterfactual_unit_assignments": conversions}


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2))
