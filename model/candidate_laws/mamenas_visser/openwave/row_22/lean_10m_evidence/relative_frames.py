"""Compare singlet return and octet mixing under the two separately booked port histories."""
import gzip
from itertools import combinations
import json

import numpy as np

from model.experiments.mamenas_visser_defect_catalogue.particle_search import colour_and_nucleons as colour
from ..archive_colour_families import measure as archive


def probabilities(left, right, singlet, source, target):
    arrived = left @ singlet @ right.T
    # Four conjugate-basis equal-tag rates give the calibrated trace-projector read.
    equal = sum(np.linalg.norm(np.diag(basis.conj().T @ arrived @ basis)) ** 2
                for basis in colour.AXES)
    fidelity = float((equal - 1) / 3)
    np.testing.assert_allclose(fidelity, (np.trace(left @ right.T) / 3) ** 2, atol=2e-12, rtol=0)
    output = left @ source @ right.T
    fixed = float(abs(np.vdot(target, output)) ** 2)
    carried = float(abs(np.vdot(left @ target @ right.T, output)) ** 2)
    return fidelity, fixed, carried


def run():
    data = json.loads(gzip.decompress(archive.RECEIPT.read_bytes()))
    run_info = json.loads(archive.RUN.read_bytes())
    assert archive.digest(archive.RUN) == data["source"]["run_sha256"]
    archive.verify_excerpt(data["excerpts"], run_info["archive"], data["source"])
    modes = colour.pair_modes()
    singlet, source, target = (modes[k].reshape(3, 3) for k in ("trace", "g3", "g2"))
    rows = []
    for owner in data["excerpts"]:
        sectors = [(owner["sector_word"] >> port) & 1 for port in range(12)]
        for sweep, (frames, _) in archive.replay_owner(owner).items():
            for p, q in combinations(range(len(frames)), 2):
                if sectors[p] != sectors[q]:
                    continue
                left, right = frames[p], frames[q]
                fidelity, crossing, carried = probabilities(left, right, singlet, source, target)
                rows.append({"row": owner["reported_row"], "sweep": sweep, "ports": [p, q],
                             "singlet_return": fidelity, "fixed_g3_to_g2": crossing,
                             "carried_g3_to_g2": carried})
    strongest = max(rows, key=lambda row: row["fixed_g3_to_g2"])
    assert max(row["carried_g3_to_g2"] for row in rows) < 1e-20
    intact = [row for row in rows if abs(row["singlet_return"] - 1) < 1e-12]
    return {"source_receipt_sha256": archive.digest(archive.RECEIPT),
            "same_sector_pair_epochs": len(rows),
            "unit_singlet_return_at_tolerance_1e-12": len(intact),
            "largest_fixed_g3_to_g2_at_unit_singlet_return": max(row["fixed_g3_to_g2"] for row in intact),
            "largest_carried_g3_to_g2": max(row["carried_g3_to_g2"] for row in rows),
            "strongest_fixed_g3_to_g2": strongest}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
