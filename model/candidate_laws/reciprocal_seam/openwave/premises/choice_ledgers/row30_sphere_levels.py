"""Row 30: valley-referenced levels of the closed Level 1 sphere with congruent mouths.

From the RER root:
    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/row30_sphere_levels.py \
        --archive OBSERVATIONS
OBSERVATIONS is the `observations` folder of release 20261203-electric-seams-v1 (run guide, RUNS.md).

PORT_GRAPH.md (row 30) shows that on a closed trivalent owner graph with congruent mouth triples the
lowest-pair levels satisfy F(2E) = -lambda for the eigenvalues lambda of the owner adjacency A, so
E - E* ~ -s lambda near the valley. This reads A from the archived Level 1 neighbours (all 120 geometric
gateways) and lists the eigenvalues nearest zero. Writes row30-sphere-levels.json beside this script.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RELEASE, SEED = "20261203-electric-seams-v1", 2026120113
MANIFEST_SHA = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
S = 0.0028113373                                   # cone coefficient of the lowest pair (CELL_SPECTRUM.md)


def main():
    cli = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    cli.add_argument("--archive", required=True, help="observations folder of the release")
    folder = Path(cli.parse_args().archive) / "level1"
    if sha256((folder / "manifest.json").read_bytes()).hexdigest() != MANIFEST_SHA:
        raise ValueError("Level 1 manifest differs from the release")
    raw = (folder / "material" / "neighbors.u32").read_bytes()
    digest = sha256(raw).hexdigest()
    if digest != json.loads((folder / "manifest.json").read_text())["files"]["level1/material/neighbors.u32"]["sha256"]:
        raise ValueError("neighbors.u32")
    g = np.frombuffer(raw, dtype="<u4").reshape(80, 3)
    A = np.zeros((80, 80))
    for i in range(80):
        A[i, g[i]] = 1
    assert (A == A.T).all() and (A.sum(axis=1) == 3).all()
    w = np.linalg.eigvalsh(A)
    near = sorted(w, key=abs)[:16]
    vals, counts = np.unique(np.round(np.abs(w), 8), return_counts=True)
    out = {"schema": "reciprocal-seam.choice-ledgers.row30-sphere-levels.v1", "release": RELEASE, "seed": SEED,
           "level1_manifest_sha256": MANIFEST_SHA, "input_sha256": {"neighbors.u32": digest},
           "zero_eigenvalue_present": bool(np.any(np.abs(w) < 1e-9)),
           "smallest_abs_lambda_with_multiplicity": [[float(v), int(c)] for v, c in zip(vals[:6], counts[:6])],
           "signed_lambda_nearest_zero": [round(float(x), 9) for x in near],
           "leading_valley_offsets_E_minus_Estar": [round(float(-S * x), 7) for x in near],
           "ratios_to_smallest": [round(float(v / vals[0]), 6) for v in vals[:6]]}
    (HERE / "row30-sphere-levels.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
