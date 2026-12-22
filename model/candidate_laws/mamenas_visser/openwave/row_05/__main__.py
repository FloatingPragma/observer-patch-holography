"""Reverse the source circulation at fixed address, and read the physical rotation archive."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_family_measurements.electron_prediction.identity import (
    __main__ as identity,
)

from ..row_03.weighed_return.instrument import loaded_source, mass, source
from .instrument import SHOTS, source_measurements, spinor_standard, summarize_raw

HERE = Path(__file__).resolve().parent
SEEDS = (560711, 560712)
ARMS = ("canonical_vector", "scalar_phase", "geometric_spinor", "dephased_paths")
WORDS = ("turn_2pi", "turn_4pi", "perpendicular_commutator")


def spatial_readback(optical):
    raw = (identity.HERE / "results.json").read_bytes()
    spatial = json.loads(raw)
    if spatial["source_sha256"] != optical["cell_excerpt_sha256"]:
        raise ValueError("spatial and recoil forms have different material provenance")
    if spatial["slots"] != ["positive_circular", "axial_host", "negative_circular"]:
        raise ValueError("unrecognized spatial enrollment")
    if len(spatial["labs"]) != 2 or spatial["ports"] != list(mass.PORTS):
        raise ValueError("incomplete source survey")
    shots = spatial["shots_per_bank"]
    radius = spatial["signed_radius"]
    output = {}
    for word in WORDS:
        output[word] = {}
        for arm in ARMS:
            readings = []
            for lab in spatial["labs"]:
                expected = {(m, p) for m in (1, 64) for p in mass.PORTS}
                if {(r["mesh"], r["port"]) for r in lab["rows"]} != expected:
                    raise ValueError("missing spatial mesh or port")
                for row in lab["rows"]:
                    if row["sector"] != 1:
                        raise ValueError("unmatched spatial source")
                    for slot in (0, 2):
                        record = row["spatial_controls"][word][arm][slot]
                        xy = [2 * c / shots - 1 for c in record["positive_xy"]]
                        for j, coord in enumerate(("X", "Y")):
                            if xy[j] != record["signed_" + coord][0]:
                                raise ValueError("spatial quadrature count mismatch")
                        readings.append(xy)
            a = np.asarray(readings)
            output[word][arm] = {
                "channels": len(a),
                "X_envelope": [
                    max(-1, float(min(a[:, 0])) - radius),
                    min(1, float(max(a[:, 0])) + radius),
                ],
                "Y_envelope": [
                    max(-1, float(min(a[:, 1])) - radius),
                    min(1, float(max(a[:, 1])) + radius),
                ],
            }
    return {
        "source_counts_sha256": hashlib.sha256(raw).hexdigest(),
        "shots": shots,
        "summary": output,
    }


def run():
    excerpt, optical, _, _ = loaded_source()
    labs = []
    materials = {}
    for p in mass.PORTS:
        _, raw, modes, _, _ = source(excerpt, p, optical["contrast"])
        materials[p] = (raw, modes)
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        rows = [source_measurements(rng, p, *v) for p, v in materials.items()]
        labs.append(
            {
                "seed": seed,
                "sources": rows,
                "spinor_standard": spinor_standard(rng),
                "summary": summarize_raw(rows),
            }
        )
    return {
        "schema": "oph.mv.openwave.circulation_spin.v1",
        "level_cell_mesh": [13, 0, 64],
        "material_excerpt_sha256": optical["cell_excerpt_sha256"],
        "measured_contrast": optical["contrast"],
        "ports": list(mass.PORTS),
        "shots_per_setting": SHOTS,
        "bookings": "One fresh AA, BB and AB pair at each contact; squared mismatch clipped to [0,2].",
        "local_counts": "source-refusal is last bin. Near counts idle, active return, active deflection. Angular counts positive, zero, negative; spinor standard positive and negative half.",
        "remote_counts": "For relay first, second active histories 00, 01, 10, 11 count remote signed Y positive, negative. Last bin is refusal.",
        "new_simultaneous_coverage": 0.99,
        "original_spatial_coverage": 0.99,
        "max_new_scalar_intervals": 8192,
        "spatial": spatial_readback(optical),
        "labs": labs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--check", action="store_true")
    modes.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = HERE / "results.json"
    data = json.dumps(run(), indent=1, allow_nan=False) + "\n"
    if args.write:
        path.write_text(data, encoding="utf-8")
    elif data != path.read_text(encoding="utf-8"):
        raise SystemExit("Circulation and rotation records changed.")
    else:
        print("Reproduced both circulation observers and all spatial controls.")


if __name__ == "__main__":
    main()
