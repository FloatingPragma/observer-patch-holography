"""Follow a polarization front, QND tag and global defect count on the same unforced trajectories."""

import argparse
import hashlib
import json
from pathlib import Path
import sys
import math
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[6]))
from model.candidate_laws.mamenas_visser import candidate as law  # noqa: E402

N = 8192
EDGES = sorted(law.LABELLING)
REFERENCE = np.array([1.0, 0.0, 0.0])
ACT = {e: sum(law.seam_kraus(e, math.sqrt(2))).real for e in EDGES}


def acquire(seed, source):
    rng = np.random.default_rng(seed)
    states = np.zeros((N, 12, 6))
    states[:, :, 3:] = REFERENCE
    if source:
        states[:, 0, 3:] = 0
        states[:, 0, :3] = REFERENCE
    events = []
    read = {}
    for sweep in range(13):
        if sweep in (0, 1, 4, 12):
            # Probability-one outcomes of the registered sector measurement;
            # orthogonal detector outcomes on independently read copies.
            p = np.square(states[:, :, :3]).sum(axis=2)
            definite = np.rint(p)
            assert np.max(abs(definite - p)) < 1e-12
            q = 1 - np.square(states[:, :, 3])
            d = rng.random(q.shape) < q.clip(0, 1)
            totals = d.sum(axis=1)
            read[str(sweep)] = dict(
                first_sector=definite.sum(axis=0).astype(int).tolist(),
                orthogonal_to_quiet=d.sum(axis=0).tolist(),
                total_histogram=np.bincount(totals, minlength=13).tolist(),
            )
        if sweep == 12:
            break
        row = []
        for i, j in EDGES:
            overlap = np.einsum("ij,ij->i", states[:, i], states[:, j])
            negative = rng.random(N) < ((1 - overlap**2) / 2).clip(0, 1)
            for k in (i, j):
                states[negative, k] = states[negative, k] @ ACT[(i, j)].T
            row.append(int(negative.sum()))
        events.append(row)
    return dict(perturbed=source, epochs=read, active_by_edge_per_sweep=events)


def collect():
    p = json.loads((HERE / "protocol.json").read_bytes())
    assert hashlib.sha256((HERE / "DESIGN.md").read_bytes()).hexdigest() == p["sha256"]
    arms = [
        acquire(np.random.SeedSequence([p["stress_seed"], int(z)]), z)
        for z in (False, True)
    ]
    for arm in arms:
        for row in arm["epochs"].values():
            assert row["first_sector"] == (
                [N] + [0] * 11 if arm["perturbed"] else [0] * 12
            )
            assert (
                all(v == 0 for v in row["orthogonal_to_quiet"])
                if not arm["perturbed"]
                else True
            )
    return dict(
        seed=p["stress_seed"],
        n=N,
        clock="completed fixed-order native seam sweeps",
        edges=EDGES,
        arms=arms,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    d = collect()
    dst = HERE / "transport.json"
    buf = json.dumps(d, separators=(",", ":"), allow_nan=False) + "\n"
    if cli.parse_args().write:
        dst.write_text(buf)
    else:
        assert json.loads(dst.read_bytes()) == json.loads(buf)
    for a in d["arms"]:
        print(
            a["perturbed"],
            [
                (t, r["orthogonal_to_quiet"][3], sum(r["orthogonal_to_quiet"]) / N)
                for t, r in a["epochs"].items()
            ],
        )
