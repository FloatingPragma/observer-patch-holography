"""Read two electric receiver histories and predict their modes from the measured chart."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


RELEASE = "20261203-electric-seams-v1"
RUN = "level202-r3000"
RUN_SHA = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
ELECTRIC_KERNEL = "de9c49ec42ac42407e5ae7b99769b1100e94c415451c8d6a29e5190f2e3c27e5"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def measure(archive):
    manifest_path = archive / RUN / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    if (digest(manifest_path), manifest["release"], manifest["electric_kernel_sha256"]) != (
        RUN_SHA, RELEASE, ELECTRIC_KERNEL
    ):
        raise ValueError("Mismatch with the pinned electric-law run")
    folder = archive / RUN / "face-field"
    for name in ("manifest.json", "ticks.ndjson"):
        if digest(folder / name) != manifest["files"][f"{RUN}/face-field/{name}"]["sha256"]:
            raise ValueError(f"Field data digest mismatch for {name}")
    chart = json.loads((folder / "manifest.json").read_text())
    if (chart["initial_face_field"], chart["field_step"], chart["denominator"]) != (0, "1/3", "9^tick"):
        raise ValueError("The modal prediction requires the registered initial condition and step")
    by_edge = {(int(a), int(b)): i for i, (a, b, _) in enumerate(chart["chart_edges_and_initial_outward_thirds"])}
    initial = np.array([value for _, _, value in chart["chart_edges_and_initial_outward_thirds"]])
    receivers = [by_edge[tuple(map(int, pair))] for pair in chart["receivers_by_offset"]]
    faces = chart["declared_faces_by_offset"]
    boundary = np.zeros((len(by_edge), len(faces)))
    for j, face in enumerate(faces):
        vertices = list(map(int, face))
        for a, b in zip(vertices, vertices[1:] + vertices[:1], strict=True):
            boundary[by_edge[min(a, b), max(a, b)], j] = 1 if a < b else -1

    # E(1) = (I - B B^T/9) E(0). Each nonzero singular mode then obeys
    # E(n+1) = (2 - s^2/9) E(n) - E(n-1), independently of the receivers.
    modes, singular, _ = np.linalg.svd(boundary, full_matrices=False)
    retained = singular > 1e-12
    modes, singular = modes[:, retained], singular[retained]
    phase = 2 * np.arcsin(singular / 6)
    amplitude = modes[receivers] * (modes.T @ initial)
    constant = initial[receivers] - amplitude.sum(axis=1)
    ticks = np.arange(chart["ticks"] + 1)
    wave = np.cos((ticks[:, None] + 0.5) * phase) / np.cos(phase / 2)
    predicted = constant + wave @ amplitude.T

    observations = []
    denominator = 1
    with (folder / "ticks.ndjson").open() as stream:
        for tick, line in enumerate(stream):
            row = json.loads(line)
            outward = [int(x, 16) for x in row["outward_numerators_hex"]]
            peer = [int(x, 16) for x in row["peer_numerators_hex"]]
            if row["tick"] != tick or outward != [-x for x in peer]:
                raise ValueError(f"Tick or facing signs differ at {tick}")
            observations.append([v / denominator for v in outward])
            denominator *= 9
    observed = np.array(observations)
    if observed.shape != predicted.shape:
        raise ValueError("Incomplete receiver series")
    residual = float(np.abs(predicted - observed).max())
    if residual > 1e-9:
        raise ValueError(f"Modal prediction differs from the electric readings by {residual}")
    result = {
        "release": RELEASE, "run": RUN, "manifest_sha256": RUN_SHA,
        "field_manifest_sha256": digest(folder / "manifest.json"),
        "electric_kernel_sha256": ELECTRIC_KERNEL,
        "input_series_sha256": digest(folder / "ticks.ndjson"),
        "field_clock_step": "1/3", "chart_radius": chart["chart_radius"],
        "number_of_seams": len(by_edge), "number_of_faces": len(faces),
        "address_offset_base": chart["key_offset_base"], "source_offset": chart["source_offset"],
        "ticks_after_initial_reading": chart["ticks"], "reciprocal_pairs_checked": int(observed.size),
        "curl_off_readings_e_over_3": chart["curl_off_outward_thirds"],
        "max_absolute_modal_prediction_error_e_over_3": residual, "receivers": [],
    }
    for i, values in enumerate(observed.T):
        signs = np.sign(values[values != 0])
        changing = np.flatnonzero(values != values[0])
        result["receivers"].append({
            "offsets": chart["receivers_by_offset"][i], "first_change_tick": int(changing[0]),
            "min_e_over_3": float(values.min()), "max_e_over_3": float(values.max()),
            "sign_reversals_between_nonzero_readings": int(np.count_nonzero(np.diff(signs))),
            "last_500_ticks_peak_to_peak_e_over_3": float(np.ptp(values[-500:])),
        })
    return result, observed


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="Electric release observations directory")
    parser.add_argument("--output", type=Path, default=Path(__file__).with_suffix(".json"))
    arguments = parser.parse_args()
    result, _ = measure(arguments.archive)
    arguments.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
