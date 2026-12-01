"""Reconstruct the signed electromagnetic direction from separately booked port records.

Run with --output FILE. The offline --archive and --table options are the
same as in colour_control.py. All weights and the weak z axis come from
the frozen native cell before loading the two observer count populations.
"""

import argparse
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp

from colour_control import BASE, COLOUR, MANIFESTS, RER, WEAK, held_records, source_table


DIRECTIONS = ("Y", "T3", "Q")
ANALYZERS = (*COLOUR, *WEAK, "22-33")
FAMILY_SIZE = len(MANIFESTS) * len(DIRECTIONS) * len(ANALYZERS)


def native_weights():
    sys.path.insert(0, str(RER))
    from model.experiments.joined_seam.current_epoch import oriented_cell_frames

    slow, fast = oriented_cell_frames()
    identity = sp.eye(3)
    for frame in (slow, fast):
        radius_squared = frame[:, 0].dot(frame[:, 0])
        assert all(sp.simplify(frame[:, j].dot(frame[:, j]) - radius_squared) == 0
                   for j in range(frame.cols))
        assert (frame * frame.T - 4 * radius_squared * identity).applyfunc(sp.simplify).is_zero_matrix
        assert (frame * sp.ones(12, 1)).applyfunc(sp.simplify).is_zero_matrix
    assert (slow * fast.T).applyfunc(sp.simplify).is_zero_matrix
    for port in range(12):
        opposite = next(j for j in range(12) if slow[:, j] == -slow[:, port])
        assert fast[:, opposite] == -fast[:, port]
    # In the colour circular projector P=(I-vv' -i[v]x)/2, the first two
    # terms cancel antipodally in the T3 sum and the last vanishes by the
    # slow/fast orthogonality just checked. In the weak block -(I+w.sigma)/2
    # the fast-frame second moment yields sigma_z/2.
    raw = np.array(fast.evalf(), dtype=float)
    normalized_wz = raw[2] / np.linalg.norm(raw, axis=0)
    y = np.ones(12) / 12
    t3 = -normalized_wz / 4
    weights = {"Y": y, "T3": t3, "Q": y + t3}
    diagonals = {"Y": [1/3, 1/3, 1/3, -1/2, -1/2],
                 "T3": [0, 0, 0, 1/2, -1/2],
                 "Q": [1/3, 1/3, 1/3, 0, -1]}
    return weights, diagonals


def measurement(calibrated_contrast, totals, plus, weights):
    signed = plus[:, 0] / totals[:, 0] - plus[:, 1] / totals[:, 1]
    value = float(weights @ signed)
    squared_weights = np.sum(weights[:, None] ** 2 / totals)
    radius = math.sqrt(math.log(2 * FAMILY_SIZE / 0.05) * squared_weights / 2)
    return {
        "calibrated_contrast": float(weights @ calibrated_contrast),
        "observed_contrast": value, "simultaneous_95_interval": [value - radius, value + radius],
    }


def project(archive, run, table, weights, diagonals):
    manifest, contract, calibration, _, _, trials, n, k = held_records(archive, run, table)
    signed = calibration[trials[:, 0]] - calibration[trials[:, 1]]
    # The rank-one plus/minus eigenvalues give the same real identity trace for
    # every port. Reversing theta makes each signed Choi-blade response *exactly*
    # linear in H_p at this angle, with the common prefactor below.
    theta = math.pi / 6
    factor = 2 * (3 + 2 * math.cos(theta)) * math.sin(theta) / 25
    records = {}
    for name, coefficients in weights.items():
        components = diagonals[name]
        fields = {}
        for blade in ANALYZERS:
            analyzer = contract["analyzers"].index(blade)
            totals = n[trials, analyzer]
            positive = k[trials, analyzer]
            if np.any(totals <= 0):
                raise ValueError("No readout on a required port and sign")
            exact = 0.0
            if "-" in blade:
                first, second = blade.split("-")
                exact = (components[int(first[0])] - components[int(second[0])]) * factor
            fields[blade] = measurement(signed[:, analyzer], totals, positive, coefficients)
            if abs(fields[blade]["calibrated_contrast"] - exact) > 1e-12:
                raise ValueError(f"Native {name} projection failed on {blade}")
        records[name] = fields
    return {"counts_sha256": manifest["provenance"]["metadata_sha256"]["detector-counts.npz"],
            "manifest_sha256": MANIFESTS[run], "table_sha256": contract["tables_sha256"],
            "raw_counts": {blade: {"admitted": n[trials, contract["analyzers"].index(blade)].tolist(),
                                   "positive": k[trials, contract["analyzers"].index(blade)].tolist()}
                           for blade in ANALYZERS},
            "projections": records}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--table", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    weights, diagonals = native_weights()
    with TemporaryDirectory(prefix="oph-q-projection-") as temp:
        table = args.table or source_table(temp)
        boards = {name: project(args.archive, name, table, weights, diagonals) for name in MANIFESTS}
    report = {
        "run_archive": BASE, "retrospective_construction": "Fixed third Pauli axis of the native fast spectral frame. Coefficients depend only on the native geometry.",
        "exact_cell_checks": "The two native frames have zero mean, antipodal pairing, isotropic second moment 4I after normalization, and zero mixed second moment. They give sum(Hp)/12 = Y and sum(-w_p,z Hp)/4 = T3. Weak determinant weights are -1 for Y and Q and zero for T3.",
        "single_stock_diagonals": diagonals, "port_weights": {k: v.tolist() for k, v in weights.items()},
        "uncertainty": f"Weighted Hoeffding conditional on assigned independent simulation draws. Union bound over {FAMILY_SIZE} contrasts across both runs.",
        "count_layout": "Raw admitted-trial and positive-click matrices are indexed by native port, then positive/negative registered pulse. Counts are reused across projections.",
        "scope": "A linear functional of separate finite pulse readouts recovers the signed response of the Q direction on the booked held code. These are neither a jointly applied pulse nor a travelling mode. Absolute charge phase of a singlet and remote source responses require further instruments.",
        "boards": boards,
    }
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    for run, board in boards.items():
        print(run, "projected Q on 33-44", board["projections"]["Q"]["33-44"]["observed_contrast"])


if __name__ == "__main__":
    main()
